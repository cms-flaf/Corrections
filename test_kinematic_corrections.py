"""Kinematic corrections applied downstream of the AnaTuple production.

- to_apply is what the stages say: a kinematic correction applies downstream only when its stages
  list that stage.
- muScaRe can be applied at any stage; metUnclustered and fatjet_mass at AnaTuple, AnalysisCache and
  HistTuple.
- Every correction name the code refers to is classified as kinematic, object-dependent or
  event-level.
- kinematicInputBranches lists the columns the kinematic corrections read.
- kinematicRecord gives the options and the providers (payloads by SHA-256) of the kinematic
  corrections; its key agrees between production and a downstream stage with the same
  configuration, and differs when an effective option or a payload differs.
- The data JEC needs no run letter in the eras whose data tags carry none, so the merged "data"
  dataset of the analysis stages works there.

Needs ROOT and an importable FLAF (run inside an analysis environment, source env.sh).
"""

import copy
import hashlib
import os
import tempfile
import re
import sys
import types
import unittest
from unittest import mock

repo = os.path.dirname(os.path.abspath(__file__))
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, os.path.dirname(repo))

import ROOT

from Corrections.Corrections import Corrections

GLOBAL_PARAMS = {
    "era": "Run3_2022EE",
    "nanoAODVersions": {"data": "22Sep23", "mc": "v12"},
    "met_type": "PuppiMET",
    "corrections": {
        "tauES": {"stage": "AnaTuple"},
        "eleES": {"stage": "AnaTuple"},
        "JEC": {"stage": "AnaTuple"},
        "JER": {"stage": "AnaTuple", "apply_jet_horns_fix": True},
        "muScaRe": {"stage": "AnaTuple", "mu_pt_for_ScaReApplication": "nano"},
        "mu": {"stage": "AnaTuple"},
        "btag": {"stages": ["AnaTuple", "HistTuple"]},
        "lumi": {"stage": "AnaTuple"},
    },
}

# The kinematic corrections GLOBAL_PARAMS configures (metUnclustered is not configured).
KINEMATIC = {"tauES", "eleES", "JEC", "JER", "muScaRe"}


def downstream(global_params=GLOBAL_PARAMS, stage="HistTuple"):
    """A copy of global_params whose kinematic corrections also apply at `stage`, as an analysis
    that computes kinematic variations there configures them."""
    params = copy.deepcopy(global_params)
    for name, corr in params["corrections"].items():
        if name in Corrections.kinematic_corrections:
            corr["stages"] = [corr.pop("stage")] + [stage]
    return params


def make_corrections(
    stage,
    global_params=GLOBAL_PARAMS,
    dataset_cfg=None,
    process_name="TT",
    isData=False,
):
    setup = types.SimpleNamespace(global_params=global_params, law_run_version="test")
    return Corrections(
        setup=setup,
        stage=stage,
        dataset_name="TTto2L2Nu",
        dataset_cfg=dataset_cfg or {},
        process_name=process_name,
        process_cfg={},
        processors={},
        isData=isData,
        trigger_class=None,
    )


class StageGating(unittest.TestCase):
    def test_stages_decide(self):
        # Must not break: a HistTuple instance applies only what the stages say.
        self.assertEqual(set(make_corrections("HistTuple").to_apply), {"btag"})
        self.assertEqual(
            set(make_corrections("AnaTuple").to_apply),
            set(GLOBAL_PARAMS["corrections"]),
        )
        corrections = make_corrections("HistTuple", global_params=downstream())
        self.assertEqual(set(corrections.to_apply), KINEMATIC | {"btag"})
        self.assertTrue(corrections.to_apply["JER"]["apply_jet_horns_fix"])


class MuScaReStage(unittest.TestCase):
    def test_muscare_runs_at_histtuple(self):
        corrections = make_corrections("HistTuple", global_params=downstream())
        corrections.to_apply = {"muScaRe": corrections.to_apply["muScaRe"]}
        calls = []

        class Provider:
            def getP4Variations(self, df, source_dict):
                calls.append("muScaRe")
                return df, source_dict

            def getMET(self, df, source_dict, met_type):
                calls.append("MET")
                return df, source_dict

        corrections.muScaRe_ = Provider()
        corrections.met_ = Provider()
        corrections.applyScaleUncertainties(ROOT.RDataFrame(1), [])
        self.assertEqual(calls, ["muScaRe", "MET"])


# Every form in which the code refers to a correction of to_apply.
NAME_ACCESS = re.compile(
    r'"(\w+)"\s+(?:not\s+)?in\s+(?:self\.)?to_apply\b'
    r'|to_apply\[\s*"(\w+)"\s*\]'
    r'|to_apply\.get\(\s*"(\w+)"'
)


def referenced_names(source):
    return {
        next(name for name in match.groups() if name)
        for match in NAME_ACCESS.finditer(source)
    }


def classified_names():
    return (
        set(Corrections.kinematic_corrections)
        | Corrections.object_dependent_corrections
        | Corrections.event_level_corrections
    )


class Classification(unittest.TestCase):
    def test_every_referenced_correction_is_classified(self):
        referenced = set()
        for file_name in sorted(os.listdir(repo)):
            if file_name.endswith(".py") and not file_name.startswith("test_"):
                with open(os.path.join(repo, file_name)) as f:
                    referenced |= referenced_names(f.read())
        referenced |= set(Corrections._shapeWeightClasses())
        self.assertIn("bosonicRecoil", referenced)
        self.assertEqual(referenced - classified_names(), set())

    def test_classes_are_disjoint(self):
        kinematic = set(Corrections.kinematic_corrections)
        objects = Corrections.object_dependent_corrections
        events = Corrections.event_level_corrections
        self.assertFalse(kinematic & objects)
        self.assertFalse(kinematic & events)
        self.assertFalse(objects & events)

    def test_check_detects_an_unclassified_name(self):
        # Negative control of the first test: names in every access form go through the same
        # extraction, and the unclassified ones are reported.
        snippet = """
if "newA" in self.to_apply: pass
if "newB" not in to_apply: pass
x = self.to_apply["newC"]
y = to_apply.get("newD", {})
if "JEC" in self.to_apply: pass
"""
        self.assertEqual(
            referenced_names(snippet) - classified_names(),
            {"newA", "newB", "newC", "newD"},
        )


class InputBranches(unittest.TestCase):
    def test_mc(self):
        columns = make_corrections("AnaTuple").kinematicInputBranches()
        expected = {
            "run",
            "luminosityBlock",
            "event",
            "Tau_decayMode",
            "Tau_genMatch",
            "Electron_r9",
            "Electron_superclusterEta",
            "Jet_rawFactor",
            "Jet_area",
            "FatJet_rawFactor",
            "FatJet_area",
            "Rho_fixedGridRhoFastjetAll",
            "GenJet_pt",
            "GenJet_eta",
            "GenJet_phi",
            "Jet_genJetIdx",
            "GenJetAK8_pt",
            "GenJetAK8_eta",
            "GenJetAK8_phi",
            "FatJet_genJetAK8Idx",
            "FatJet_msoftdrop",
            "FatJet_subJetIdx1",
            "FatJet_subJetIdx2",
            "SubJet_pt",
            "SubJet_eta",
            "SubJet_phi",
            "SubJet_mass",
            "SubJet_rawFactor",
            "Muon_charge",
            "Muon_nTrackerLayers",
            "Muon_bsConstrainedPt",
            "Muon_looseId",
            "isData",
        }
        self.assertEqual(set(columns), expected)
        self.assertEqual(columns, sorted(columns))

    def test_data(self):
        columns = set(
            make_corrections("AnaTuple", isData=True).kinematicInputBranches()
        )
        self.assertIn("Electron_seedGain", columns)
        # The soft-drop mass is rebuilt from the subjets in data too.
        self.assertTrue(
            {
                "FatJet_msoftdrop",
                "FatJet_subJetIdx1",
                "FatJet_subJetIdx2",
                "SubJet_pt",
                "SubJet_eta",
                "SubJet_phi",
                "SubJet_mass",
                "SubJet_rawFactor",
            }
            <= columns
        )
        self.assertFalse({c for c in columns if c.startswith("Gen")})
        self.assertNotIn("Tau_genMatch", columns)

    def test_fsr_and_id_selection(self):
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["muScaRe"]["fsr_enabled"] = {"HistTuple": True}
        params["corrections"]["muScaRe"][
            "id_selection"
        ] = "Muon_mediumId && Muon_pt > 3"
        corrections = make_corrections("HistTuple", global_params=downstream(params))
        columns = set(corrections.kinematicInputBranches())
        self.assertIn("Muon_mediumId", columns)
        self.assertIn("Muon_pt", columns)
        self.assertNotIn("Muon_looseId", columns)
        self.assertTrue(
            {"Muon_pfRelIso04_all", "Muon_fsrPhotonIdx", "FsrPhoton_pt"} <= columns
        )
        # The fsr flag is stage-keyed: at AnaTuple it is off here.
        at_anatuple = set(
            make_corrections("AnaTuple", global_params=params).kinematicInputBranches()
        )
        self.assertNotIn("FsrPhoton_pt", at_anatuple)
        self.assertNotIn("Muon_pfRelIso04_all", at_anatuple)

    def test_muscare_hybrid_and_flat_flags(self):
        # Every column MuonEnergyScale_corr.py reads beyond CreateRecoP4's Muon_{pt,eta,phi,mass,idx}
        # and p4 branches is listed for hybrid + FSR.
        with open(os.path.join(repo, "MuonEnergyScale_corr.py")) as f:
            source = f.read()
        body = source[source.index("    def _apply_fsr") :]
        read = set()
        for expr in re.findall(r'"""(.*?)"""', body, re.S):
            read |= set(
                re.findall(
                    r"\b(?:Muon|FsrPhoton)_\w+\b"
                    r"|\bisData\b|\bluminosityBlock\b|\bevent\b",
                    expr,
                )
            )
        # Exclude CreateRecoP4 standard columns / outputs and the Muon_p4_* branches it builds.
        create_reco_p4 = {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_idx"}
        read = {
            c
            for c in read
            if c not in create_reco_p4
            and not c.startswith("Muon_p4_")
            and not c.startswith("Muon_pfRelIso04_all_fsrCorr")
        }
        self.assertIn("Muon_bsConstrainedChi2", read)
        self.assertIn("Muon_pfRelIso04_all", read)

        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["muScaRe"]["mu_pt_for_ScaReApplication"] = "hybrid"
        params["corrections"]["muScaRe"]["apply_fsr_recovery"] = True
        columns = set(
            make_corrections("AnaTuple", global_params=params).kinematicInputBranches()
        )
        self.assertEqual(read - columns, set())
        self.assertIn("Muon_bsConstrainedChi2", columns)
        self.assertIn("Muon_pfRelIso04_all", columns)

        # Non-hybrid modes do not require Muon_bsConstrainedChi2.
        for mode in ("nano", "bsConstrainedPt"):
            with self.subTest(mode=mode):
                p = copy.deepcopy(GLOBAL_PARAMS)
                p["corrections"]["muScaRe"]["mu_pt_for_ScaReApplication"] = mode
                cols = set(
                    make_corrections(
                        "AnaTuple", global_params=p
                    ).kinematicInputBranches()
                )
                self.assertNotIn("Muon_bsConstrainedChi2", cols)

        # Stage-keyed fsr_enabled takes precedence over flat apply_fsr_recovery.
        params["corrections"]["muScaRe"]["fsr_enabled"] = {"AnaTuple": False}
        cols_override = set(
            make_corrections("AnaTuple", global_params=params).kinematicInputBranches()
        )
        self.assertNotIn("FsrPhoton_pt", cols_override)
        self.assertNotIn("Muon_pfRelIso04_all", cols_override)

    def test_fatjet_mass(self):
        # Every column the C++ calls of fatjet_mass.py read is listed (MC only).
        with open(os.path.join(repo, "fatjet_mass.py")) as f:
            source = f.read()
        body = source[source.index("    def getP4Variations") :]
        read = set()
        for call in re.findall(r'::\w+\((.*?)\)"', body, re.S):
            read |= set(
                re.findall(
                    r"\b(?:GenPart|GenJetAK8|SubGenJetAK8|FatJet)_\w+\b"
                    r"|\brun\b|\bluminosityBlock\b|\bevent\b",
                    call,
                )
            )
        self.assertGreater(len(read), 10)
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["fatjet_mass"] = {"stage": "AnaTuple"}
        columns = set(
            make_corrections("AnaTuple", global_params=params).kinematicInputBranches()
        )
        self.assertEqual(read - columns, set())
        data = make_corrections("AnaTuple", isData=True, global_params=params)
        self.assertNotIn("SubGenJetAK8_mass", data.kinematicInputBranches())
        for stage in ["AnalysisCache", "HistTuple"]:
            corrections = make_corrections(
                stage, global_params=downstream(params, stage)
            )
            self.assertIn("fatjet_mass", corrections.to_apply)

    def test_met_unclustered(self):
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["metUnclustered"] = {"stage": "AnaTuple"}
        columns = set(
            make_corrections("AnaTuple", global_params=params).kinematicInputBranches()
        )
        self.assertTrue(
            {
                "PuppiMET_ptUnclusteredUp",
                "PuppiMET_ptUnclusteredDown",
                "PuppiMET_phiUnclusteredUp",
                "PuppiMET_phiUnclusteredDown",
            }
            <= columns
        )
        data = make_corrections("AnaTuple", isData=True, global_params=params)
        self.assertNotIn("PuppiMET_ptUnclusteredUp", data.kinematicInputBranches())
        # Allowed at the stages that compute kinematic variations, refused elsewhere.
        for stage in ["AnalysisCache", "HistTuple"]:
            corrections = make_corrections(
                stage, global_params=downstream(params, stage)
            )
            self.assertIn("metUnclustered", corrections.to_apply)
        with self.assertRaisesRegex(RuntimeError, "metUnclustered"):
            make_corrections(
                "AnaTupleMerge", global_params=downstream(params, "AnaTupleMerge")
            )

    def test_no_kinematic_corrections(self):
        self.assertEqual(make_corrections("HistTuple").kinematicInputBranches(), [])


class Record(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.files = {}
        for name in [
            "tau.json",
            "ele_id.json",
            "ele_es.json",
            "jet.json",
            "smear.json",
            "mu.json",
        ]:
            path = os.path.join(self.tmp.name, name)
            with open(path, "w") as f:
                f.write(name)
            self.files[name] = path

    def tearDown(self):
        self.tmp.cleanup()

    def stub_providers(self, corrections, files=None):
        # The producers the record reads, with the constructor arguments the real ones pass.
        files = files or self.files
        provider = lambda cpp_class, *args, cpp_args=None: types.SimpleNamespace(
            provider=types.SimpleNamespace(
                cpp_class=cpp_class, args=args, cpp_args=cpp_args
            )
        )
        corrections.tau_ = provider(
            "correction::TauCorrProvider",
            cpp_args=f'"{files["tau.json"]}", "2018v2p5", {{ {{1, 2}} }}, "2022_postEE"',
        )
        corrections.ele_ = provider(
            "correction::EleCorrProvider",
            files["ele_id.json"],
            files["ele_es.json"],
            "id",
            "es",
        )
        corrections.jet_ = provider(
            "correction::JetCorrectionProvider",
            files["jet.json"],
            files["smear.json"],
            "Summer22EE_22Sep2023_V3_MC",
            False,
            True,
        )
        corrections.muScaRe_ = provider(
            "correction::MuonScaReCorrProvider", files["mu.json"]
        )
        return corrections

    def sha(self, name):
        return hashlib.sha256(name.encode()).hexdigest()

    def test_content(self):
        record = self.stub_providers(make_corrections("AnaTuple")).kinematicRecord()
        self.assertEqual(set(record), KINEMATIC | {"MET"})
        self.assertEqual(record["MET"], {"options": {"met_type": "PuppiMET"}})
        self.assertEqual(record["JER"]["options"], {"apply_jet_horns_fix": True})
        self.assertEqual(
            record["muScaRe"]["options"],
            {
                "mu_pt_for_ScaReApplication": "nano",
                "scare_enabled": True,
                "fsr_enabled": False,
                "id_selection": "Muon_looseId",
            },
        )
        self.assertEqual(record["JEC"]["provider"], record["JER"]["provider"])
        jet_args = record["JEC"]["provider"]["args"]
        self.assertEqual(
            jet_args[0],
            {"file": self.files["jet.json"], "sha256": self.sha("jet.json")},
        )
        self.assertEqual(jet_args[2:], ["Summer22EE_22Sep2023_V3_MC", False, True])
        tau_args = record["tauES"]["provider"]["cpp_args"]
        self.assertEqual(
            tau_args[0],
            {"file": self.files["tau.json"], "sha256": self.sha("tau.json")},
        )
        self.assertEqual(
            "".join(a for a in tau_args[1:]), ', "2018v2p5", { {1, 2} }, "2022_postEE"'
        )

    def test_data_has_no_tau_provider(self):
        record = self.stub_providers(
            make_corrections("AnaTuple", isData=True)
        ).kinematicRecord()
        self.assertEqual(record["tauES"], {"options": {}})
        self.assertIn("provider", record["JEC"])

    def test_same_configuration_downstream_agrees(self):
        production = self.stub_providers(make_corrections("AnaTuple")).kinematicRecord()
        # The production of an analysis that computes downstream has the same configuration.
        production_ds = self.stub_providers(
            make_corrections("AnaTuple", global_params=downstream())
        ).kinematicRecord()
        here = self.stub_providers(
            make_corrections("HistTuple", global_params=downstream())
        ).kinematicRecord()
        self.assertEqual(
            Corrections.kinematicRecordKey(production),
            Corrections.kinematicRecordKey(here),
        )
        self.assertEqual(
            Corrections.kinematicRecordKey(production_ds),
            Corrections.kinematicRecordKey(here),
        )

    def test_payload_paths_do_not_matter(self):
        moved = {}
        for name, path in self.files.items():
            moved[name] = path + ".copy"
            with open(moved[name], "w") as f:
                f.write(name)
        a = self.stub_providers(make_corrections("AnaTuple")).kinematicRecord()
        b = self.stub_providers(make_corrections("AnaTuple"), moved).kinematicRecord()
        self.assertNotEqual(a, b)
        self.assertEqual(
            Corrections.kinematicRecordKey(a), Corrections.kinematicRecordKey(b)
        )

    def test_changed_payload_differs(self):
        a = self.stub_providers(make_corrections("AnaTuple")).kinematicRecord()
        other = dict(self.files)
        other["jet.json"] = os.path.join(self.tmp.name, "jet_v2.json")
        with open(other["jet.json"], "w") as f:
            f.write("jet v2")
        b = self.stub_providers(make_corrections("AnaTuple"), other).kinematicRecord()
        self.assertNotEqual(
            Corrections.kinematicRecordKey(a)["JEC"],
            Corrections.kinematicRecordKey(b)["JEC"],
        )
        self.assertEqual(
            Corrections.kinematicRecordKey(a)["eleES"],
            Corrections.kinematicRecordKey(b)["eleES"],
        )

    def test_stage_keyed_option_differs(self):
        # fsr_enabled is on for HistTuple only: the downstream muScaRe is not what production applied.
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["muScaRe"]["fsr_enabled"] = {"HistTuple": True}
        production = self.stub_providers(
            make_corrections("AnaTuple", global_params=params)
        ).kinematicRecord()
        here = self.stub_providers(
            make_corrections("HistTuple", global_params=downstream(params))
        ).kinematicRecord()
        self.assertNotEqual(
            Corrections.kinematicRecordKey(production)["muScaRe"],
            Corrections.kinematicRecordKey(here)["muScaRe"],
        )
        self.assertEqual(
            Corrections.kinematicRecordKey(production)["JEC"],
            Corrections.kinematicRecordKey(here)["JEC"],
        )

    def test_muscare_flat_flags_and_hybrid_options(self):
        # Flat apply_scare / apply_fsr_recovery resolve to the same canonical record key as
        # equivalent stage-keyed scare_enabled / fsr_enabled, without leaking the flat keys.
        flat_params = copy.deepcopy(GLOBAL_PARAMS)
        flat_params["corrections"]["muScaRe"].update(
            apply_scare=False, apply_fsr_recovery=True
        )
        stage_params = copy.deepcopy(GLOBAL_PARAMS)
        stage_params["corrections"]["muScaRe"].update(
            scare_enabled={"AnaTuple": False, "HistTuple": False},
            fsr_enabled={"AnaTuple": True, "HistTuple": True},
        )
        flat_rec = self.stub_providers(
            make_corrections("AnaTuple", global_params=flat_params)
        ).kinematicRecord()
        stage_rec = self.stub_providers(
            make_corrections("HistTuple", global_params=downstream(stage_params))
        ).kinematicRecord()
        self.assertNotIn("apply_scare", flat_rec["muScaRe"]["options"])
        self.assertNotIn("apply_fsr_recovery", flat_rec["muScaRe"]["options"])
        self.assertFalse(flat_rec["muScaRe"]["options"]["scare_enabled"])
        self.assertTrue(flat_rec["muScaRe"]["options"]["fsr_enabled"])
        self.assertEqual(
            Corrections.kinematicRecordKey(flat_rec),
            Corrections.kinematicRecordKey(stage_rec),
        )

        # Stage-keyed dict wins over flat flags and leaves no stale flat key in the record.
        both_params = copy.deepcopy(flat_params)
        both_params["corrections"]["muScaRe"]["scare_enabled"] = {"AnaTuple": True}
        both_rec = self.stub_providers(
            make_corrections("AnaTuple", global_params=both_params)
        ).kinematicRecord()
        self.assertTrue(both_rec["muScaRe"]["options"]["scare_enabled"])
        self.assertNotIn("apply_scare", both_rec["muScaRe"]["options"])

        # Hybrid mode and FSR/BSC cut parameters enter the record key.
        hybrid_params = copy.deepcopy(GLOBAL_PARAMS)
        hybrid_params["corrections"]["muScaRe"].update(
            mu_pt_for_ScaReApplication="hybrid",
            bsConstrainedChi2_max=25.0,
            fsr_min_pt=2.5,
        )
        base_rec = self.stub_providers(make_corrections("AnaTuple")).kinematicRecord()
        hybrid_rec = self.stub_providers(
            make_corrections("AnaTuple", global_params=hybrid_params)
        ).kinematicRecord()
        self.assertNotEqual(
            Corrections.kinematicRecordKey(base_rec)["muScaRe"],
            Corrections.kinematicRecordKey(hybrid_rec)["muScaRe"],
        )
        hybrid_changed = copy.deepcopy(hybrid_params)
        hybrid_changed["corrections"]["muScaRe"]["bsConstrainedChi2_max"] = 30.0
        hybrid_changed_rec = self.stub_providers(
            make_corrections("AnaTuple", global_params=hybrid_changed)
        ).kinematicRecord()
        self.assertNotEqual(
            Corrections.kinematicRecordKey(hybrid_rec)["muScaRe"],
            Corrections.kinematicRecordKey(hybrid_changed_rec)["muScaRe"],
        )

    def test_met_type_differs(self):
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["met_type"] = "PFMET"
        a = self.stub_providers(make_corrections("AnaTuple")).kinematicRecord()
        b = self.stub_providers(
            make_corrections("AnaTuple", global_params=params)
        ).kinematicRecord()
        key_a = Corrections.kinematicRecordKey(a)
        key_b = Corrections.kinematicRecordKey(b)
        self.assertNotEqual(key_a["MET"], key_b["MET"])
        self.assertEqual(
            {k: v for k, v in key_a.items() if k != "MET"},
            {k: v for k, v in key_b.items() if k != "MET"},
        )

    def test_relative_name_is_not_a_payload(self):
        # A string that names a file only relative to the working directory is an argument.
        cwd = os.getcwd()
        os.chdir(self.tmp.name)
        try:
            corrections = self.stub_providers(make_corrections("AnaTuple"))
            corrections.jet_.provider.args = ("jet.json", "tag")
            record = corrections.kinematicRecord()
        finally:
            os.chdir(cwd)
        self.assertEqual(record["JEC"]["provider"]["args"], ["jet.json", "tag"])

    def test_key_keeps_options_named_file(self):
        record = {
            "JEC": {
                "options": {"file": "a"},
                "provider": {"args": [{"file": "/x", "sha256": "s"}]},
            }
        }
        self.assertEqual(
            Corrections.kinematicRecordKey(record),
            {
                "JEC": {
                    "options": {"file": "a"},
                    "provider": {"args": [{"sha256": "s"}]},
                }
            },
        )

    def test_fatjet_mass(self):
        # Options only (a Python producer, no C++ provider); the same key downstream.
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["fatjet_mass"] = {"stage": "AnaTuple", "jms": 0.02}
        production = self.stub_providers(
            make_corrections("AnaTuple", global_params=params)
        ).kinematicRecord()
        here = self.stub_providers(
            make_corrections("HistTuple", global_params=downstream(params))
        ).kinematicRecord()
        self.assertEqual(production["fatjet_mass"], {"options": {"jms": 0.02}})
        self.assertEqual(
            Corrections.kinematicRecordKey(production),
            Corrections.kinematicRecordKey(here),
        )

    def test_met_unclustered(self):
        # Options only (it has no provider); the same key at production and downstream.
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["metUnclustered"] = {"stage": "AnaTuple"}
        for isData in [False, True]:
            with self.subTest(isData=isData):
                production = self.stub_providers(
                    make_corrections("AnaTuple", global_params=params, isData=isData)
                ).kinematicRecord()
                here = self.stub_providers(
                    make_corrections(
                        "HistTuple", global_params=downstream(params), isData=isData
                    )
                ).kinematicRecord()
                self.assertEqual(production["metUnclustered"], {"options": {}})
                self.assertIn("MET", production)
                self.assertEqual(
                    Corrections.kinematicRecordKey(production),
                    Corrections.kinematicRecordKey(here),
                )

    def test_no_kinematic_corrections(self):
        self.assertEqual(make_corrections("HistTuple").kinematicRecord(), {})


class DataJecTags(unittest.TestCase):
    def jec_tags(self, campaign, sample_name):
        from Corrections import jet

        captured = {}

        def provider(*args):
            captured["args"] = args
            return types.SimpleNamespace(ref="provider")

        with mock.patch.object(
            jet, "CppProvider", side_effect=provider
        ), mock.patch.object(jet, "declareProviderHeader"), mock.patch.dict(
            os.environ, {"ANALYSIS_PATH": os.environ.get("ANALYSIS_PATH", "/")}
        ):
            jet.JetCorrProducer(campaign, True, sample_name)
        args = captured["args"]
        # (class, jet json, smear json, jec_tag, other_jec_tag, jer_tag, algo,
        #  fatjet json, fatjec_tag, other_fatjec_tag, ...)
        return args[4], args[9]

    def test_merged_data_dataset(self):
        from Corrections.CorrectionsCore import campaign_names

        lettered_names = {
            "2022_Summer22": "Muon_Run2022C",
            "2022_Summer22EE": "Muon_Run2022F",
            "2023_Summer23": "Muon0_Run2023C_v1",
            "2023_Summer23BPix": "Muon0_Run2023D_v1",
            "2024_Summer24": "Muon0_Run2024C",
            "2025_Summer24": "Muon0_Run2025C",
            "2026_Summer24": "Muon0_Run2026B",
        }
        run3 = [c for e, c in campaign_names.items() if e.startswith("Run3_")]
        # A new Run 3 era has to be added here.
        self.assertEqual(sorted(run3), sorted(lettered_names))
        for campaign, lettered in lettered_names.items():
            with self.subTest(campaign=campaign):
                self.assertEqual(
                    self.jec_tags(campaign, "data"), self.jec_tags(campaign, lettered)
                )

    def test_letter_still_required_where_used(self):
        # 2022_Prompt's data tag carries the run letter: the merged dataset cannot give it.
        with self.assertRaises(RuntimeError):
            self.jec_tags("2022_Prompt", "data")


if __name__ == "__main__":
    unittest.main()
