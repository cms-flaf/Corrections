import hashlib
import os
import re
import itertools

from .CorrectionsCore import *
from FLAF.Common.shared_mc import shared_mc_in_era_expr, shared_mc_split


def _ana_caches_with_denom_key(ana_caches, key):
    """Expose ``ana_caches[*][key]`` as ``denominator`` for defineDenominator."""
    if key == "denominator":
        return ana_caches
    remapped = {}
    for ds_name, cache in ana_caches.items():
        if key not in cache:
            raise RuntimeError(
                f"AnaCache for '{ds_name}' has no '{key}'. Re-run AnaTupleFileTask "
                "so both the full and in-era denominators are stored."
            )
        remapped[ds_name] = dict(cache)
        remapped[ds_name]["denominator"] = cache[key]
    return remapped


def _fileSha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _isPayload(text):
    return os.path.isabs(text) and os.path.isfile(text)


def _providerRecord(provider):
    """Class and constructor arguments of a CppProvider; a payload file (an argument, or a quoted
    string in a C++ argument list, that is the absolute path of an existing file) as
    {"file", "sha256"}.
    """

    def value(argument):
        if isinstance(argument, str) and _isPayload(argument):
            return {"file": argument, "sha256": _fileSha256(argument)}
        if isinstance(argument, (str, bool, int, float)) or argument is None:
            return argument
        return str(argument)

    record = {"class": provider.cpp_class}
    if provider.cpp_args is None:
        record["args"] = [value(argument) for argument in provider.args]
    else:
        record["cpp_args"] = [
            (
                value(text[1:-1])
                if text.startswith('"') and _isPayload(text[1:-1])
                else text
            )
            for text in re.split(r'("[^"]*")', provider.cpp_args)
            if text
        ]
    return record


class Corrections:
    # Corrections that change reconstructed four-momenta and, through them, MET, or MET alone
    # (metUnclustered) or the AK8 jet mass alone (fatjet_mass), variations only: the Central
    # kinematics and the shape variations defined by applyScaleUncertainties.
    kinematic_corrections = (
        "tauES",
        "eleES",
        "JEC",
        "JER",
        "muScaRe",
        "metUnclustered",
        "fatjet_mass",
    )
    # Other corrections that read reconstructed objects (weights, and the bosonic recoil of MET):
    # a kinematic variation changes their result, so they have to be evaluated on the objects
    # of the variation they act on.
    object_dependent_corrections = frozenset(
        {
            "tauID",
            "mu",
            "ele",
            "trigger",
            "btag",
            "puJetID",
            "fatjet",
            "dy_hhbbtautau",
            "dy_hhbbww",
            "bosonicRecoil",
        }
    )
    # Corrections that read only generator- or event-level quantities.
    event_level_corrections = frozenset(
        {
            "lumi",
            "xs",
            "gen",
            "base",
            "Vpt",
            "pu",
            "parton_shower",
            "pdf",
            "qcd_scale",
            "top_pt",
        }
    )

    def __init__(
        self,
        *,
        setup,
        stage,
        dataset_name,
        dataset_cfg,
        process_name,
        process_cfg,
        processors,
        isData,
        trigger_class,
        aggregated_caches=None,
    ):
        self.global_params = setup.global_params
        # {producer -> localized aggregated-cache file path}, provided by the task layer
        # (law localizes the AnalysisCacheAggregationTask output). Used for version-dependent
        # inputs such as the BtagShape normalization, instead of reconstructing the path.
        self.aggregated_caches = aggregated_caches or {}
        self.dataset_name = dataset_name
        self.dataset_cfg = dataset_cfg
        self.process_name = process_name
        self.process_cfg = process_cfg
        self.isData = isData
        self.trigger_dict = trigger_class.trigger_dict if trigger_class else {}

        self.era = self.global_params["era"]
        self.stage = stage
        self.law_run_version = setup.law_run_version

        # A dataset can switch corrections off by name, per NanoAOD source (the tag FLAF reads
        # it from, as for fileNamePattern: one analysis reads a dataset from DAS, another from a
        # skim), e.g. a shape weight whose input its NanoAOD does not carry. A disabled
        # correction is not in to_apply. The datasets are shared by the analyses: a shape
        # weight one of them does not use is simply not there to disable, while any other name
        # has to be one this analysis knows.
        nano_version = self.global_params.get("nanoAODVersions", {}).get(
            "data" if isData else "mc", "HLepRare"
        )
        self.disabled_corrections = set(
            (dataset_cfg or {}).get("disabled_corrections", {}).get(nano_version, [])
        )
        shape_weight_names = {name for name, _ in self.shape_weight_producers}
        known_corrections = set(shape_weight_names)
        for cfg in [dataset_cfg, process_cfg, self.global_params]:
            if cfg:
                known_corrections.update(cfg.get("corrections", {}).keys())
        unknown = self.disabled_corrections - known_corrections
        if unknown:
            raise RuntimeError(
                f"Dataset {dataset_name}: disabled_corrections names unknown corrections:"
                f" {sorted(unknown)}"
            )

        self.to_apply = {}
        disabled_shape_weights = {}
        correction_origins = {}
        for cfg_name, cfg in [
            ("dataset", dataset_cfg),
            ("process", process_cfg),
            ("global", self.global_params),
        ]:
            if not cfg:
                continue
            for corr_name, corr_params in cfg.get("corrections", {}).items():
                if "stage" in corr_params and "stages" in corr_params:
                    raise RuntimeError(
                        f"correction {corr_name} in {cfg_name} has both 'stage' and 'stages' defined. Please use only one of them."
                    )
                corr_stages = corr_params.get("stages", [])
                if "stage" in corr_params:
                    corr_stages.append(corr_params["stage"])
                if corr_name in shape_weight_names:
                    if "enabled" in corr_params:
                        raise RuntimeError(
                            f"correction {corr_name} in {cfg_name}: 'enabled' is no longer"
                            " an option. A shape weight is computed at AnaTuple and read"
                            " back at its later stages."
                        )
                    if "AnaTuple" not in corr_stages:
                        raise RuntimeError(
                            f"correction {corr_name} in {cfg_name}: a shape weight is"
                            " computed at AnaTuple, so its stages must include AnaTuple."
                        )
                if stage not in corr_stages:
                    continue
                if corr_name in self.to_apply or corr_name in disabled_shape_weights:
                    print(
                        f"Warning: correction {corr_name} is already defined in {correction_origins[corr_name]}. Skipping definition from {cfg_name}",
                        file=sys.stderr,
                    )
                    continue
                if (
                    "processes" in corr_params
                    and process_name not in corr_params["processes"]
                ):
                    continue
                correction_origins[corr_name] = cfg_name
                if corr_name in self.disabled_corrections:
                    if corr_name in shape_weight_names:
                        disabled_shape_weights[corr_name] = corr_params
                    continue
                self.to_apply[corr_name] = corr_params

        # The MET unclustered-energy and AK8 jet mass variations are built from NanoAOD branches,
        # as new shifted trees: at the stages that call applyScaleUncertainties (AnaTuple, and
        # AnalysisCache and HistTuple when they compute kinematic variations).
        for name in ["metUnclustered", "fatjet_mass"]:
            if name in self.to_apply and stage not in (
                "AnaTuple",
                "AnalysisCache",
                "HistTuple",
            ):
                raise RuntimeError(
                    f"correction {name}: stage {stage} is not allowed, it applies at AnaTuple,"
                    " or at AnalysisCache and HistTuple to compute kinematic variations."
                )

        if len(self.to_apply) > 0:
            print(
                f"Corrections to apply: {', '.join(self.to_apply.keys())}",
                file=sys.stderr,
            )

        # What each shape weight does at this stage. It is computed at AnaTuple, where the
        # anaCache denominators are summed, and read back at the later stages, where the base
        # weights are built from the persisted branches. A shape weight the dataset disables
        # keeps its branches, with every member 1, so that they and its denominators exist for
        # every dataset of a process and the histogram stage finds weight_base_<var>_rel (= 1)
        # everywhere.
        computing = stage == "AnaTuple"
        self.shape_weights = {}
        for corr_name, cfg in self.to_apply.items():
            if corr_name in shape_weight_names:
                self.shape_weights[corr_name] = (
                    "compute" if computing else "read",
                    cfg,
                )
        for corr_name, cfg in disabled_shape_weights.items():
            self.shape_weights[corr_name] = ("unit" if computing else "read", cfg)
        if disabled_shape_weights:
            print(
                f"Shape weights with every member 1 for {dataset_name}:"
                f" {', '.join(sorted(disabled_shape_weights))}",
                file=sys.stderr,
            )

        # A producer whose variations are not Up/Down declares its scales here, before
        # anything enumerates them: the anaCache merge reads the denominator grid before
        # a single weight is defined. Every configured one is registered, also at a stage
        # that does not list it, so that the histogram stages see its scales too.
        self.registerConfiguredSourceScales(self.global_params)
        shape_weight_classes = self._shapeWeightClasses()
        for corr_name, (_, cfg) in self.shape_weights.items():
            cls = shape_weight_classes[corr_name]
            if hasattr(cls, "scales"):
                for source in cls.uncSource:
                    registerSourceScales(source, cls.scales(cfg))

        self.all_processors = processors

        if "xs" in self.to_apply or "base" in self.to_apply:
            self.xs_denom_processors = {}
            self.xs_print_history = set()
            self.denom_print_history = set()

            for p_name, proc in self.all_processors.items():
                has_xs_fn = hasattr(proc, "onAnaTuple_defineCrossSection")
                has_denom_fn = hasattr(proc, "onAnaTuple_defineDenominator")
                has_default_denom_attr = hasattr(proc, "default_denom_processor")
                if not (has_xs_fn or has_denom_fn or has_default_denom_attr):
                    continue
                if not (has_xs_fn and has_denom_fn and has_default_denom_attr):
                    raise RuntimeError(
                        f"Processor {p_name} must implementonAnaTuple_defineCrossSection, onAnaTuple_defineDenominator and default_denom_processor, or neither of them."
                    )
                is_default = proc.default_denom_processor
                suffix = "" if is_default else f"_{p_name}"
                if suffix in self.xs_denom_processors:
                    raise RuntimeError(
                        f"Multiple processors have the same suffix {suffix} for cross section and denominator definition. This is not supported."
                    )
                self.xs_denom_processors[suffix] = p_name
            if len(self.xs_denom_processors) > 0 and "" not in self.xs_denom_processors:
                raise RuntimeError(
                    "No processor is set as default for cross section and denominator definition."
                )

        self.xs_db_ = None
        self.tau_ = None
        self.met_ = None
        self.trg_ = None
        self.btag_ = None
        self.pu_ = None
        self.parton_shower_ = None
        self.pdf_ = None
        self.qcd_scale_ = None
        self.dy_hhbbtautau_ = None
        self.dy_hhbbww_ = None
        self.top_pt_ = None
        self.mu_ = None
        self.muScaRe_ = None
        self.ele_ = None
        self.puJetID_ = None
        self.jet_ = None
        self.fatjet_ = None
        self.fatjet_mass_ = None
        self.Vpt_ = None
        self.JetVetoMap_ = None
        self.btag_shape_norm_ = None
        self.bosonicRecoil_ = None

    @property
    def xs_db(self):
        if self.xs_db_ is None:
            from FLAF.Common.CrossSectionDB import CrossSectionDB

            self.xs_db_ = CrossSectionDB.Load(
                os.environ["ANALYSIS_PATH"],
                self.global_params["crossSectionsFile"],
            )
        return self.xs_db_

    @property
    def pu(self):
        if self.pu_ is None:
            from .pu import puWeightProducer

            self.pu_ = puWeightProducer(campaign=campaign_names[self.era])
        return self.pu_

    @property
    def parton_shower(self):
        if self.parton_shower_ is None:
            from .parton_shower import psWeightProducer

            self.parton_shower_ = psWeightProducer(
                branch=self.to_apply.get("parton_shower", {}).get("branch", "PSWeight")
            )
        return self.parton_shower_

    @property
    def pdf(self):
        if self.pdf_ is None:
            from .pdf import pdfWeightProducer

            cfg = self.to_apply.get("pdf", {})
            self.pdf_ = pdfWeightProducer(
                branch=cfg.get("branch", "LHEPdfWeight"),
                n_members=cfg.get("n_members", 103),
            )
        return self.pdf_

    @property
    def qcd_scale(self):
        if self.qcd_scale_ is None:
            from .qcd_scale import qcdScaleWeightProducer

            cfg = self.to_apply.get("qcd_scale", {})
            # The leftover nominal factor is shared with pdf (see qcd_scale.h) and must
            # reach weight_base once: pdf applies it when it is computed here, otherwise
            # (not configured, or disabled for this dataset) this producer does.
            self.qcd_scale_ = qcdScaleWeightProducer(
                branch=cfg.get("branch", "LHEScaleWeight"),
                applies_nominal="pdf" not in self.to_apply,
            )
        return self.qcd_scale_

    @property
    def dy_hhbbtautau(self):
        if self.dy_hhbbtautau_ is None:
            from .DY_hhbbtautau import DYbbtautauCorrProducer

            njets_branch = self.to_apply.get("dy_hhbbtautau", {}).get(
                "njets_branch", "nJet"
            )
            ntags_branch = self.to_apply.get("dy_hhbbtautau", {}).get(
                "ntags_branch", "nBJets"
            )
            pt_ll_gen = self.to_apply.get("dy_hhbbtautau", {}).get(
                "pt_ll_gen", "pt_ll_gen"
            )
            self.dy_hhbbtautau_ = DYbbtautauCorrProducer(
                era=self.era,
                njets_branch=njets_branch,
                ntags_branch=ntags_branch,
                pt_ll_gen=pt_ll_gen,
            )
        return self.dy_hhbbtautau_

    @property
    def dy_hhbbww(self):
        if self.dy_hhbbww_ is None:
            from .DY_hhbbww import DYbbwwCorrProducer

            njets_branch = self.to_apply.get("dy_hhbbww", {}).get(
                "njets_branch", "nJet"
            )
            pt_ll = self.to_apply.get("dy_hhbbww", {}).get("pt_ll", "pt_lep1_lep2")
            self.dy_hhbbww_ = DYbbwwCorrProducer(
                era=self.era,
                njets_branch=njets_branch,
                pt_ll=pt_ll,
            )
        return self.dy_hhbbww_

    @property
    def top_pt(self):
        if self.top_pt_ is None:
            from .top_pt import TopPtCorrProducer

            cfg = self.to_apply.get("top_pt", {})
            self.top_pt_ = TopPtCorrProducer(
                era=self.era,
                branch=cfg.get("branch", "TTInfo_top_pt"),
                parameterization=cfg.get("parameterization", "data_nlo"),
                max_pt=cfg.get("max_pt", None),
            )
        return self.top_pt_

    @property
    def Vpt(self):
        if self.Vpt_ is None:
            from .Vpt import VptCorrProducer

            self.Vpt_ = VptCorrProducer(self.to_apply["Vpt"]["type"], self.era)
        return self.Vpt_

    @property
    def JetVetoMap(self):
        if self.JetVetoMap_ is None:
            from .JetVetoMap import JetVetoMapProvider

            self.JetVetoMap_ = JetVetoMapProvider(self.era)
        return self.JetVetoMap_

    @property
    def tau(self):
        if self.tau_ is None:
            from .tau import TauCorrProducer

            self.tau_ = TauCorrProducer(
                era=self.era,
                config=self.global_params,
                columns=self.to_apply.get("tauID", {}).get("columns", {}),
            )
        return self.tau_

    @property
    def jet(self):
        if self.jet_ is None:
            from .jet import JetCorrProducer

            self.jet_ = JetCorrProducer(
                campaign_names[self.era], self.isData, self.dataset_name
            )
        return self.jet_

    @property
    def fatjet(self):
        if self.fatjet_ is None:
            from .fatjet import FatJetCorrProducer

            self.fatjet_ = FatJetCorrProducer(
                campaign=campaign_names[self.era],
                ana=self.to_apply.get("fatjet", {}).get("ana", ""),
                tagger=self.to_apply.get("fatjet", {}).get("tagger", ""),
                fatjetName=self.to_apply.get("fatjet", {}).get("fatJetName", ""),
                light_mistag=self.to_apply.get("fatjet", {}).get("light_mistag", False),
                isData=self.isData,
            )
        return self.fatjet_

    @property
    def fatjet_mass(self):
        if self.fatjet_mass_ is None:
            from .fatjet_mass import FatJetMassProducer

            self.fatjet_mass_ = FatJetMassProducer(self.to_apply.get("fatjet_mass", {}))
        return self.fatjet_mass_

    @property
    def btag(self):
        if self.btag_ is None:
            from .btag import bTagCorrProducer

            params = self.to_apply["btag"]
            self.btag_ = bTagCorrProducer(
                campaign=campaign_names[self.era],
                jetCollection=params["jetCollection"],
                tagger=params["tagger"],
                loadEfficiency=params.get("loadEfficiency", False),
                useSplitJes=params.get("useSplitJes", False),
                wantShape=params.get("wantShape", True),
            )
        return self.btag_

    @property
    def met(self):
        if self.met_ is None:
            from .met import METCorrProducer

            self.met_ = METCorrProducer()
        return self.met_

    @property
    def mu(self):
        if self.mu_ is None:
            from .mu import MuCorrProducer

            self.mu_ = MuCorrProducer(
                era=self.era, columns=self.to_apply["mu"].get("columns", {})
            )
        return self.mu_

    def _muScaReOptions(self):
        params = self.to_apply["muScaRe"]
        if "scare_enabled" in params:
            apply_scare = params["scare_enabled"].get(self.stage, True)
        else:
            apply_scare = params.get("apply_scare", True)
        if "fsr_enabled" in params:
            apply_FSR = params["fsr_enabled"].get(self.stage, False)
        else:
            apply_FSR = params.get("apply_fsr_recovery", False)
        id_selection = params.get("id_selection", "Muon_looseId")
        return apply_scare, apply_FSR, id_selection

    @property
    def muScaRe(self):
        if self.muScaRe_ is None:
            from .MuonEnergyScale_corr import MuonEnergyScaleProducer

            mu_scare_cfg = self.to_apply["muScaRe"]
            apply_scare, apply_FSR, id_selection = self._muScaReOptions()
            # false (default): one combined ScaRe source; true: MuScale and MuRes
            split_scale_resolution = mu_scare_cfg.get("split_scale_resolution", False)
            self.muScaRe_ = MuonEnergyScaleProducer(
                campaign_names[self.era],
                self.isData,
                mu_scare_cfg.get("mu_pt_for_ScaReApplication", "nano"),
                apply_scare=apply_scare,
                apply_fsr_recovery=apply_FSR,
                id_selection=id_selection,
                split_scale_resolution=split_scale_resolution,
                fsr_min_pt=mu_scare_cfg.get("fsr_min_pt", 2.0),
                fsr_max_dR=mu_scare_cfg.get("fsr_max_dR", 0.4),
                fsr_max_relIso03=mu_scare_cfg.get("fsr_max_relIso03", 1.8),
                bsConstrainedChi2_max=mu_scare_cfg.get("bsConstrainedChi2_max", 30.0),
            )
        return self.muScaRe_

    @property
    def ele(self):
        if self.ele_ is None:
            from .electron import EleCorrProducer

            self.ele_ = EleCorrProducer(
                campaign=campaign_names[self.era],
                columns=self.to_apply.get("ele", {}).get("columns", {}),
                isData=self.isData,
                reco_sf=self.to_apply.get("ele", {}).get("reco_sf", False),
            )
        return self.ele_

    @property
    def puJetID(self):
        if self.puJetID_ is None:
            from .puJetID import puJetIDCorrProducer

            self.puJetID_ = puJetIDCorrProducer(campaign_names[self.era])
        return self.puJetID_

    @property
    def trg(self):
        if self.trg_ is None:
            if not self.era.split("_")[0].startswith("Run3"):
                raise RuntimeError(
                    f"Trigger corrections exist for the Run 3 eras only, not for era {self.era}."
                )
            from .triggersRun3 import TrigCorrProducer

            self.trg_ = TrigCorrProducer(
                campaign_names[self.era], self.global_params, self.trigger_dict
            )
        return self.trg_

    @property
    def bosonicRecoil(self):
        if self.bosonicRecoil_ is None:
            from .bosonicRecoil import BosonicRecoilCorrection

            self.bosonicRecoil_ = BosonicRecoilCorrection(
                era=self.era,
                config=self.to_apply.get("bosonicRecoil", {}),
                isData=self.isData,
                dataset_name=self.dataset_name,
                process_name=self.process_name,
                process_cfg=self.process_cfg,
            )
        return self.bosonicRecoil_

    @property
    def btag_norm(self):
        if self.btag_shape_norm_ is None:
            if not self.isData:
                from .btag import btagShapeWeightCorrector

                params = self.to_apply["btag"]
                producer = params["normCacheProducer"]
                producers = self.global_params["payload_producers"]
                bins = producers[producer]["bins"]
                if isinstance(bins.get("groups"), dict):
                    # compact form (channel groups x nJet range), expanded by FLAF into the
                    # same {<group>_<n>: cut} cells the BtagShape producer used
                    from FLAF.Analysis.BtagShapeNorm import expand_bins

                    bins = expand_bins(bins)
                if producer not in self.aggregated_caches:
                    raise RuntimeError(
                        f"Aggregated cache for producer '{producer}' was not provided to "
                        f"Corrections (available: {sorted(self.aggregated_caches)}). It must "
                        f"be localized and passed by the task layer (HistTupleProducerTask)."
                    )
                norm_file_path = self.aggregated_caches[producer]
                print(f"Applying shape weight normalization from {norm_file_path}")
                self.btag_shape_norm_ = btagShapeWeightCorrector(
                    norm_file_path=norm_file_path, bins=bins
                )
            else:
                raise RuntimeError("btag_shape_norm not applicable to data.")
        return self.btag_shape_norm_

    def applyScaleUncertainties(self, df, ana_reco_objects):
        source_dict = {central: []}
        # MC only; the stage is checked in __init__.
        apply_met_unclustered = "metUnclustered" in self.to_apply and not self.isData
        if "tauES" in self.to_apply and not self.isData:
            df, source_dict = self.tau.getES(df, source_dict)
        if "eleES" in self.to_apply:
            df, source_dict = self.ele.getES(df, source_dict)
        if "JEC" in self.to_apply or "JER" in self.to_apply:
            apply_jes = "JEC" in self.to_apply and not self.isData
            apply_jer = "JER" in self.to_apply and not self.isData
            apply_jet_horns_fix_ = (
                "JER" in self.to_apply
                and self.to_apply["JER"].get("apply_jet_horns_fix", False)
                and not self.isData
            )
            df, source_dict = self.jet.getP4Variations(
                df, source_dict, apply_jer, apply_jes, apply_jet_horns_fix_
            )
        # AK8 mass scale and resolution (MC only): after JEC/JER, which they start from.
        if "fatjet_mass" in self.to_apply and not self.isData:
            df, source_dict = self.fatjet_mass.getP4Variations(df, source_dict)
        if "muScaRe" in self.to_apply:
            df, source_dict = self.muScaRe.getP4Variations(df, source_dict)
        if (
            "tauES" in self.to_apply
            or "JEC" in self.to_apply
            or "JER" in self.to_apply
            or "eleES" in self.to_apply
            or "muScaRe" in self.to_apply
            or apply_met_unclustered
        ):
            df, source_dict = self.met.getMET(
                df, source_dict, self.global_params["met_type"]
            )
        if apply_met_unclustered:
            df, source_dict = self.met.getUnclusteredVariations(
                df, source_dict, self.global_params["met_type"]
            )

        return defineUnshiftedVariations(df, source_dict, ana_reco_objects)

    def kinematicRecord(self):
        """What the kinematic corrections in to_apply apply at this stage, for the record an
        anaTuple keeps of them: per correction its options (without the stages; the stage-keyed
        muScaRe options resolved for this stage) and the C++ provider it uses, with every payload
        file given by path and SHA-256. kinematicRecordKey(record) is the part that has to agree
        between two stages; the paths may differ between checkouts."""
        # The correction's C++ provider; metUnclustered and fatjet_mass have none.
        providers = {
            "tauES": "tau",
            "eleES": "ele",
            "JEC": "jet",
            "JER": "jet",
            "muScaRe": "muScaRe",
        }
        record = {}
        for name in Corrections.kinematic_corrections:
            if name not in self.to_apply:
                continue
            options = {
                key: value
                for key, value in self.to_apply[name].items()
                if key not in ("stage", "stages")
            }
            if name == "muScaRe":
                apply_scare, apply_FSR, id_selection = self._muScaReOptions()
                options.pop("apply_scare", None)
                options.pop("apply_fsr_recovery", None)
                options.update(
                    scare_enabled=apply_scare,
                    fsr_enabled=apply_FSR,
                    id_selection=id_selection,
                )
            entry = {"options": options}
            # applyScaleUncertainties does not apply the tau ES to data.
            if name in providers and not (name == "tauES" and self.isData):
                entry["provider"] = _providerRecord(
                    getattr(self, providers[name]).provider
                )
            record[name] = entry
        if record:
            # applyScaleUncertainties carries every kinematic correction into this MET.
            record["MET"] = {"options": {"met_type": self.global_params["met_type"]}}
        return record

    @staticmethod
    def kinematicRecordKey(record):
        """The record without the payload paths: a payload {"file", "sha256"} becomes its
        checksum."""
        if isinstance(record, dict):
            if set(record) == {"file", "sha256"}:
                return {"sha256": record["sha256"]}
            return {
                key: Corrections.kinematicRecordKey(value)
                for key, value in record.items()
            }
        if isinstance(record, list):
            return [Corrections.kinematicRecordKey(value) for value in record]
        return record

    def kinematicInputBranches(self):
        """Columns the kinematic corrections in to_apply read, besides the four-momenta of the
        reconstructed collections and of MET that FLAF's CreateRecoP4 builds (with
        Electron_superclusterEta, which CreateRecoP4 derives from Electron_deltaEtaSC where the
        input has no such branch). Tau_genMatch and isData are FLAF columns of the AnaTuple
        production. An input that lacks one of them cannot give the kinematic variations.
        """
        columns = set()
        if "tauES" in self.to_apply and not self.isData:
            columns.update(["Tau_decayMode", "Tau_genMatch"])
        if "eleES" in self.to_apply:
            columns.update(["Electron_r9", "Electron_superclusterEta", "run"])
            if self.isData:
                columns.add("Electron_seedGain")
            else:
                columns.update(["luminosityBlock", "event"])
        if "JEC" in self.to_apply or "JER" in self.to_apply:
            columns.update(
                [
                    "Jet_rawFactor",
                    "Jet_area",
                    "FatJet_rawFactor",
                    "FatJet_area",
                    "Rho_fixedGridRhoFastjetAll",
                    "run",
                    "event",
                ]
            )
            # The soft-drop mass of the AK8 jets is rebuilt from their subjets.
            from .jet import JetCorrProducer

            columns.update(JetCorrProducer.subjet_inputs)
            if not self.isData:
                columns.update(
                    [
                        "GenJet_pt",
                        "GenJet_eta",
                        "GenJet_phi",
                        "Jet_genJetIdx",
                        "GenJetAK8_pt",
                        "GenJetAK8_eta",
                        "GenJetAK8_phi",
                        "FatJet_genJetAK8Idx",
                    ]
                )
        if "muScaRe" in self.to_apply:
            mu_scare_cfg = self.to_apply["muScaRe"]
            _, apply_FSR, id_selection = self._muScaReOptions()
            columns.update(
                [
                    "Muon_charge",
                    "Muon_nTrackerLayers",
                    "Muon_bsConstrainedPt",
                    "isData",
                    "event",
                    "luminosityBlock",
                ]
            )
            if mu_scare_cfg.get("mu_pt_for_ScaReApplication", "nano") == "hybrid":
                columns.add("Muon_bsConstrainedChi2")
            columns.update(re.findall(r"\bMuon_\w+", id_selection))
            if apply_FSR:
                columns.update(
                    [
                        "Muon_pfRelIso04_all",
                        "Muon_fsrPhotonIdx",
                        "FsrPhoton_pt",
                        "FsrPhoton_eta",
                        "FsrPhoton_phi",
                        "FsrPhoton_dROverEt2",
                        "FsrPhoton_relIso03",
                        "FsrPhoton_electronIdx",
                    ]
                )
        if "fatjet_mass" in self.to_apply and not self.isData:
            columns.update(
                [
                    "FatJet_particleNet_massCorr",
                    "FatJet_genJetAK8Idx",
                    "GenPart_pdgId",
                    "GenPart_genPartIdxMother",
                    "GenPart_eta",
                    "GenPart_phi",
                    "GenPart_mass",
                    "GenJetAK8_eta",
                    "GenJetAK8_phi",
                    "SubGenJetAK8_pt",
                    "SubGenJetAK8_eta",
                    "SubGenJetAK8_phi",
                    "SubGenJetAK8_mass",
                    "run",
                    "luminosityBlock",
                    "event",
                ]
            )
        if "metUnclustered" in self.to_apply and not self.isData:
            met = self.global_params["met_type"]
            columns.update(
                f"{met}_{var}Unclustered{scale}"
                for var in ["pt", "phi"]
                for scale in ["Up", "Down"]
            )
        return sorted(columns)

    def prepareStitchingVariables(self, df):
        # Define any columns the stitching processors select on (e.g. a gen-level
        # decay-mode or dilepton mass) once, before the cross-section and denominator
        # expressions reference them. Processors that only use native nanoAOD branches
        # (e.g. LHE_Vpt/LHE_NpNLO) leave the frame unchanged.
        prepared = set()
        for p_name in self.xs_denom_processors.values():
            if p_name in prepared:
                continue
            prepared.add(p_name)
            df = self.all_processors[p_name].onAnaTuple_prepareDataFrame(df)
        return df

    def defineCrossSection(self, df, crossSectionBranchBase):
        branches = []
        if len(self.xs_denom_processors) == 0:
            raise RuntimeError(
                "No processor implements onAnaTuple_defineCrossSection method"
            )
        for suffix, p_name in self.xs_denom_processors.items():
            branch = f"{crossSectionBranchBase}{suffix}"
            if branch not in self.xs_print_history:
                print(f"Using processor {p_name} to define {branch}.", file=sys.stderr)
                self.xs_print_history.add(branch)
            xs_processor = self.all_processors[p_name]
            df = xs_processor.onAnaTuple_defineCrossSection(
                df, branch, self.xs_db, self.dataset_name, self.dataset_cfg
            )
            branches.append(branch)
        return df, branches

    # Corrections whose weights enter the normalisation weight as shape variations,
    # in the order getNormalisationCorrections runs them. Both the anaCache denominator
    # and the `base` numerator are built from this one list, so they cannot disagree
    # about which factors belong to a variation.
    shape_weight_producers = [
        ("pu", "pu"),  # (correction name in global.yaml, attribute on self)
        ("parton_shower", "parton_shower"),
        ("top_pt", "top_pt"),
        ("pdf", "pdf"),
        ("qcd_scale", "qcd_scale"),
    ]

    @staticmethod
    def _shapeWeightClasses():
        from .pu import puWeightProducer
        from .parton_shower import psWeightProducer
        from .top_pt import TopPtCorrProducer
        from .pdf import pdfWeightProducer
        from .qcd_scale import qcdScaleWeightProducer

        return {
            "pu": puWeightProducer,
            "parton_shower": psWeightProducer,
            "top_pt": TopPtCorrProducer,
            "pdf": pdfWeightProducer,
            "qcd_scale": qcdScaleWeightProducer,
        }

    @classmethod
    def registerConfiguredSourceScales(cls, global_params):
        """Register the scales of every configured shape weight whose variations are an
        indexed family (the PDF members, the QCD-scale points), whatever the stage.

        A Corrections instance registers only the shape weights of its own stage, and the
        histogram stages either build one at a stage where these weights are not listed
        (HistTuple) or build none (HistFromNtuple, HistMerger). There `getScales("pdf")`
        would fall back to Up/Down. Calling this with the global parameters makes every
        stage see the same scales as AnaTuple, where the weights were made.
        """
        classes = cls._shapeWeightClasses()
        for corr_name, cfg in (global_params.get("corrections") or {}).items():
            producer = classes.get(corr_name)
            if producer is None or not hasattr(producer, "scales"):
                continue
            for source in producer.uncSource:
                registerSourceScales(source, producer.scales(cfg or {}))

    def registerShapeWeights(self, registry, return_variations=True):
        """Populate a ShapeWeightRegistry with the shape weights of this stage.

        Every mode registers: a branch written at AnaTuple has to be nameable again at
        AnaTupleMerge, where it is read back from the tuple.
        """
        classes = self._shapeWeightClasses()
        for corr_name, _ in self.shape_weight_producers:
            if corr_name not in self.shape_weights:
                continue
            cls = classes[corr_name]
            registry.register(
                corr_name,
                cls.uncSource if return_variations else [],
                cls.branchName,
            )
        return registry

    def defineShapeWeights(self, df, return_variations=True):
        """Define the shape-weight branches computed at this stage (none where they are read)."""
        branches = []
        classes = self._shapeWeightClasses()
        for corr_name, attr in self.shape_weight_producers:
            mode, _ = self.shape_weights.get(corr_name, (None, None))
            if mode == "compute":
                df, producer_branches = getattr(self, attr).getWeight(
                    df,
                    return_variations=return_variations,
                    return_list_of_branches=True,
                )
                branches.extend(producer_branches)
            elif mode == "unit":
                cls = classes[corr_name]
                sources = [central] + (cls.uncSource if return_variations else [])
                for source in sources:
                    for scale in getScales(source):
                        branch_name = cls.branchName(source, scale)
                        df = df.Define(branch_name, "1.f")
                        branches.append(branch_name)
        return df, branches

    def defineDenominator(self, df, denomBranch, unc_source, unc_scale, ana_caches):
        branches = []
        if len(self.xs_denom_processors) == 0:
            raise RuntimeError(
                "No processor implements onAnaTuple_defineDenominator method"
            )
        for suffix, p_name in self.xs_denom_processors.items():
            branch = f"{denomBranch}{suffix}"
            if branch not in self.denom_print_history:
                print(
                    f"Using processor {p_name} to define {branch}.",
                    file=sys.stderr,
                )
                self.denom_print_history.add(branch)
            denom_processor = self.all_processors[p_name]
            df = denom_processor.onAnaTuple_defineDenominator(
                df,
                branch,
                p_name,
                self.dataset_name,
                unc_source,
                unc_scale,
                ana_caches,
            )
            branches.append((suffix, branch))
        return df, branches

    def getNormalisationCorrections(
        self,
        df,
        *,
        lepton_legs,
        offline_legs,
        trigger_names,
        unc_source,
        unc_scale,
        ana_caches,
        return_variations=True,
        use_genWeight_sign_only=True,
    ):
        # print(f"corrections to apply {self.to_apply}")
        isCentral = unc_source == central
        all_weights = []
        lumi_weight_name = "weight_lumi"
        if "lumi" in self.to_apply:
            lumi = self.global_params["luminosity"]
            df = df.Define(lumi_weight_name, f"float({lumi})")
            all_weights.append(lumi_weight_name)

        # xs_denom_processors only exists when "xs"/"base" normalisation is set up (anaTuple
        # stage). getNormalisationCorrections is also called at the histogram stage (via the
        # analysis histTupleDef) where it is absent, so guard with getattr.
        if getattr(self, "xs_denom_processors", None):
            df = self.prepareStitchingVariables(df)

        crossSectionBranchBase = "weight_xs"
        if "xs" in self.to_apply:
            df, crossSectionBranches = self.defineCrossSection(
                df, crossSectionBranchBase
            )
            all_weights.extend(crossSectionBranches)

        gen_weight_name = "weight_gen"
        if "gen" in self.to_apply:
            genWeight_def = (
                "std::copysign<float>(1.f, genWeight)"
                if use_genWeight_sign_only
                else "genWeight"
            )
            df = df.Define(gen_weight_name, genWeight_def)
            all_weights.append(gen_weight_name)

        shape_weight_registry = self.registerShapeWeights(
            ShapeWeightRegistry(),
            return_variations=return_variations and isCentral,
        )
        shape_weights_dict = shape_weight_registry.asDict()
        df, shape_weight_branches = self.defineShapeWeights(
            df, return_variations=return_variations and isCentral
        )
        all_weights.extend(shape_weight_branches)

        if "dy_hhbbtautau" in self.to_apply:
            df, dy_branches = self.dy_hhbbtautau.getWeight(
                df,
                return_variations=return_variations and isCentral,
                return_list_of_branches=True,
            )

            all_weights.extend(dy_branches)

        if "dy_hhbbww" in self.to_apply:
            df, dy_bbww_branches = self.dy_hhbbww.getWeight(
                df,
                return_variations=return_variations and isCentral,
                return_list_of_branches=True,
            )

            all_weights.extend(dy_bbww_branches)

        if "base" in self.to_apply:
            shared_mc = self.global_params.get("shared_mc")
            if shared_mc and not self.isData:
                split_mod, lo, hi, _ = shared_mc_split(
                    self.global_params["era"], shared_mc
                )
                df = df.Define(
                    "__shared_mc_in_era", shared_mc_in_era_expr(split_mod, lo, hi)
                )
            for (
                shape_unc_source,
                shape_unc_scale,
            ), shape_weights in shape_weights_dict.items():
                shape_unc_name = getSystName(shape_unc_source, shape_unc_scale)
                denomBranchBase = f"__denom_{shape_unc_name}"
                df, denom_branches = self.defineDenominator(
                    df, denomBranchBase, shape_unc_source, shape_unc_scale, ana_caches
                )
                denom_cmb_by_suffix = {}
                if shared_mc and not self.isData and shape_unc_name == central:
                    df, denom_cmb_branches = self.defineDenominator(
                        df,
                        f"{denomBranchBase}_cmb",
                        shape_unc_source,
                        shape_unc_scale,
                        _ana_caches_with_denom_key(ana_caches, "denominator_cmb"),
                    )
                    denom_cmb_by_suffix = {
                        suffix: branch for suffix, branch in denom_cmb_branches
                    }
                shape_weights_product = (
                    " * ".join(shape_weights) if len(shape_weights) > 0 else "1.0"
                )
                for suffix, denomBranch in denom_branches:
                    weight_name_central = f"weight_base{suffix}"
                    crossSectionBranch = f"{crossSectionBranchBase}{suffix}"
                    if shape_unc_name == central:
                        weight_name = weight_name_central
                        weight_out_name = weight_name
                    else:
                        weight_name = f"{weight_name_central}_{shape_unc_name}"
                        weight_out_name = f"{weight_name}_rel"
                    numer = (
                        f"{gen_weight_name} * {lumi_weight_name} * "
                        f"{crossSectionBranch} * {shape_weights_product}"
                    )
                    weight_formula = f"{numer} / {denomBranch}"
                    df = df.Define(weight_name, f"static_cast<float>({weight_formula})")
                    if shape_unc_name != central:
                        df = df.Define(
                            weight_out_name,
                            f"static_cast<float>({weight_name}/{weight_name_central})",
                        )
                    all_weights.append(weight_out_name)
                    if shared_mc and shape_unc_name == central:
                        cmb_weight = f"{weight_name_central}_cmb"
                        if self.isData:
                            df = df.Define(
                                cmb_weight,
                                f"static_cast<float>({weight_name_central})",
                            )
                        else:
                            cmb_denom = denom_cmb_by_suffix[suffix]
                            df = df.Define(
                                cmb_weight,
                                f"static_cast<float>(__shared_mc_in_era && ({cmb_denom} != 0) "
                                f"? ({numer} / {cmb_denom}) : 0.f)",
                            )
                        all_weights.append(cmb_weight)

            # The shape weights are inputs to weight_base_*; the tuple keeps the base
            # weights, not the per-member columns they were built from.
            all_weights = [w for w in all_weights if w not in shape_weight_branches]

        if "Vpt" in self.to_apply:
            df, Vpt_SF_branches = self.Vpt.getSF(df, isCentral, return_variations)
            all_weights.extend(Vpt_SF_branches)
            df, Vpt_DYw_branches = self.Vpt.getDYSF(df, isCentral, return_variations)
            all_weights.extend(Vpt_DYw_branches)
        if "tauID" in self.to_apply:
            df, tau_SF_branches = self.tau.getSF(
                df, lepton_legs, isCentral, return_variations
            )
            all_weights.extend(tau_SF_branches)
        if "btag" in self.to_apply:
            btag_sf_mode = self.to_apply["btag"]["modes"].get(self.stage, "none")
            if btag_sf_mode in ["shape", "shape_and_norm", "wp"]:
                if btag_sf_mode == "shape":
                    df, bTagSF_branches = self.btag.getBTagShapeSF(
                        df, unc_source, unc_scale, isCentral, return_variations
                    )
                elif btag_sf_mode == "shape_and_norm":
                    assert (
                        self.btag_norm is not None
                    ), "btagShapeWeightCorrector must be initialzied at in `shape_and_norm` mode."

                    df, bTagSF_branches = self.btag.getBTagShapeSF(
                        df, unc_source, unc_scale, isCentral, return_variations
                    )

                    df = self.btag_norm.UpdateBtagWeight(
                        df=df,
                        unc_src=unc_source,
                        unc_scale=unc_scale,
                        sf_branches=bTagSF_branches,
                    )
                else:
                    df, bTagSF_branches = self.btag.getBTagWPSF(
                        df, isCentral and return_variations, isCentral
                    )
                all_weights.extend(bTagSF_branches)
            elif btag_sf_mode != "none":
                raise RuntimeError(
                    f"btag mode {btag_sf_mode} not recognized. Supported modes are 'shape', 'shape_and_norm', 'wp' and 'none'."
                )

        if "mu" in self.to_apply:
            lowPt = self.to_apply["mu"].get("lowPt", True)
            if self.mu.low_available and lowPt:
                df, lowPtmuID_SF_branches = self.mu.getLowPtMuonIDSF(
                    df, lepton_legs, isCentral, return_variations
                )
                all_weights.extend(lowPtmuID_SF_branches)
            midPt = self.to_apply["mu"].get("midPt", True)
            if self.mu.med_available and midPt:
                df, muID_SF_branches = self.mu.getMuonIDSF(
                    df, lepton_legs, isCentral, return_variations
                )
                all_weights.extend(muID_SF_branches)
            hiPt = self.to_apply["mu"].get("hiPt", True)
            if self.mu.high_available and hiPt:
                df, highPtmuID_SF_branches = self.mu.getHighPtMuonIDSF(
                    df, lepton_legs, isCentral, return_variations
                )
                all_weights.extend(highPtmuID_SF_branches)

        if "ele" in self.to_apply:
            df, eleID_SF_branches = self.ele.getIDSF(
                df, lepton_legs, isCentral, return_variations
            )
            all_weights.extend(eleID_SF_branches)

        if "puJetID" in self.to_apply:
            df, puJetID_SF_branches = self.puJetID.getPUJetIDEff(
                df, isCentral, return_variations
            )
            all_weights.extend(puJetID_SF_branches)
        if "trigger" in self.to_apply:
            mode = self.to_apply["trigger"]["mode"]
            if mode == "SF":
                df, trg_SF_branches = self.trg.getSF(
                    df,
                    trigger_names,
                    lepton_legs,
                    isCentral and return_variations,
                    isCentral,
                    extraFormat=self.to_apply["trigger"].get("extraFormat", {}),
                )
                all_weights.extend(trg_SF_branches)
            elif mode == "efficiency":
                df, trg_SF_branches = self.trg.getEff(
                    df, trigger_names, offline_legs, self.trigger_dict
                )
                all_weights.extend(trg_SF_branches)
            else:
                raise RuntimeError(
                    f"Trigger correction mode {mode} not recognized. Supported modes are 'SF' and 'efficiency'."
                )

        if "fatjet" in self.to_apply:
            # bbWW fatjet corrections taken from here
            # https://indico.cern.ch/event/1573622/#6-updates-on-ak8-calibration-f
            df, fatjet_SF_branches = self.fatjet.getSF(df, isCentral, return_variations)
            all_weights.extend(fatjet_SF_branches)

        return df, all_weights

    def applyBosonicRecoil(self, df):
        if self.stage != "HistTuple":
            return df

        if self.isData:
            return df

        if "bosonicRecoil" not in self.to_apply:
            return df

        return self.bosonicRecoil.applyBosonicRecoilCorrections(
            df, self.process_cfg, self.to_apply
        )


# amcatnlo problem
# https://cms-talk.web.cern.ch/t/correct-way-to-stitch-lo-w-jet-inclusive-and-jet-binned-samples/17651/3
# https://cms-talk.web.cern.ch/t/stitching-fxfx-merged-njet-binned-samples/16751/7
