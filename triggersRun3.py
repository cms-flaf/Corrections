import os
from .CorrectionsCore import *
from FLAF.Common.Utilities import *
import yaml
import re

# Tau JSON POG integration for tau legs in eTau, muTau, diTau:
# # https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/tree/master/POG/TAU?ref_type=heads

# singleEle + e/mu legs for xTriggers eTau, muTau:
# https://twiki.cern.ch/twiki/bin/view/CMS/EgHLTScaleFactorMeasurements

# singleMu : files taken from https://gitlab.cern.ch/cms-muonPOG/muonefficiencies/-/tree/master/Run2/UL and saved locally

# singleTau: https://twiki.cern.ch/twiki/bin/viewauth/CMS/TauTrigger#Run_II_Trigger_Scale_Factors
# singleTau: Legacy bc there are no UL as mentioned herehttps://cms-pub-talk.web.cern.ch/t/tau-pog-review/8404/4
# singleTau: 2016 - (HLT_VLooseIsoPFTau120_Trk50_eta2p1_v OR HLT_VLooseIsoPFTau140_Trk50_eta2p1_v) - 0.88 +/- 0.08
# singleTau: 2017 - HLT_MediumChargedIsoPFTau180HighPtRelaxedIso_Trk50_eta2p1_v - 1.08 +/- 0.10
# singleTau: 2018 - (HLT_MediumChargedIsoPFTau180HighPtRelaxedIso_Trk50_eta2p1_v) - 	0.87 +/- 0.11

# singleTau;diTau run3: https://gitlab.cern.ch/cms-tau-pog/jsonpog-integration/-/tree/TauPOG_v2_deepTauV2p5/POG/TAU?ref_type=heads
# crossTrigger run3 : https://gitlab.cern.ch/cms-higgs-leprare/hleprare/-/tree/master/TriggerScaleFactors?ref_type=heads
# singleEle : /cvmfs/cms-griddata.cern.ch/cat/metadata/EGM/{campaign}/electronHlt.json.gz
# singleMu : /cvmfs/cms-griddata.cern.ch/cat/metadata/MUO/{campaign}/muon_Z.json.gz
# missing efficiencies for singleMu --> run2 eff are https://gitlab.cern.ch/cms-muonPOG/muonefficiencies/-/tree/master (but run3 is missing also on this folder)


# SFSources_bbtautau = { 'ditau': [ "ditau_DM0","ditau_DM1", "ditau_3Prong"], 'singleMu':['singleMu'],'singleTau':['singleTau'], 'singleEle':['singleEle'],'etau':['etau_ele',"etau_DM0","etau_DM1", "etau_3Prong",],'mutau':['mutau_mu',"mutau_DM0","mutau_DM1", "mutau_3Prong"]}

taujsonfileversion = "2025-10-01"


class TrigCorrProducer:
    eTRG_jsonPath = (
        "/cvmfs/cms-griddata.cern.ch/cat/metadata/EGM/{}/latest/electronHlt.json.gz"
    )
    MuTRG_jsonPath = os.path.join(
        os.environ["ANALYSIS_PATH"], "Corrections/data/TRG/{}/MuHlt_abseta_pt_wEff.json"
    )
    MuTRG_SF_jsonPath = (
        "/cvmfs/cms-griddata.cern.ch/cat/metadata/MUO/{}/latest/muon_Z.json.gz"
    )
    TauTRG_jsonPath = (
        "/cvmfs/cms-griddata.cern.ch/cat/metadata/TAU/{}/latest/tau.json.gz"
        # + taujsonfileversion
        # + "/tau_DeepTau2018v2p5_{}.json.gz"
    )
    muTauTRG_jsonPath = os.path.join(
        os.environ["ANALYSIS_PATH"],
        "Corrections/data/TRG/{}/CrossMuTauHlt_MuLeg_v1.json",
    )
    eTauTRG_jsonPath = os.path.join(
        os.environ["ANALYSIS_PATH"],
        "Corrections/data/TRG/{}/CrossEleTauHlt_EleLeg_v1.json",
    )
    TaujetTRG_jsonPath = os.path.join(
        os.environ["ANALYSIS_PATH"],
        "Corrections/data/TRG/{}/DiTauJetHlt_JetLeg_v1.json",
    )

    SFSources = {
        "singleIsoMu": ["IsoMu24"],
        "singleEleWpTight": ["singleEle"],
        "singleMu": ["IsoMu24"],
        "singleEle": ["singleEle"],
        "ditau": ["ditau_DM0", "ditau_DM1", "ditau_3Prong"],
    }

    @staticmethod
    def _json_trg_key(leg, campaign):
        keys = leg["jsonTRGcorrection_key"]
        if campaign in keys:
            return keys[campaign]
        for fallback in ("2025_Summer24", "2024_Summer24"):
            if fallback in keys:
                return keys[fallback]
        raise KeyError(campaign)

    def __init__(self, campaign, config, trigger_dict):
        # json_correction_path = eval(trigger_dict['ditaujet']['legs'][1]["jsonTRGcorrection_path"])
        tau_filename_dict = {
            "2022_Summer22": "2022_preEE",
            "2022_Summer22EE": "2022_postEE",
            "2023_Summer23": "2023_preBPix",
            "2023_Summer23BPix": "2023_postBPix",
            "2024_Summer24": "2023_postBPix",  # local HLepRare cross-trigger JSONs; official TAU json is 2024
            "2025_Summer24": "2023_postBPix",  # tmp patch since it is currently missing
            "2025_Winter25": "2023_postBPix",  # tmp patch since it is currently missing
            "2026_Summer24": "2023_postBPix",  # placeholder
        }

        self.campaign = campaign
        self.config = config
        self.trigger_dict = trigger_dict

        egm_campaign = (
            "2024_Summer24"
            if campaign.startswith("2025") or campaign.startswith("2026")
            else campaign
        )  # 2025/2026 have no electronHlt.json.gz
        jsonFile_e = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.eTRG_jsonPath.format(
                pog_folder_names["EGM"][egm_campaign]
            ),
        )
        jsonFile_Tau = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.TauTRG_jsonPath.format(pog_folder_names["TAU"][campaign]),
        )
        jsonFile_Mu = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.MuTRG_jsonPath.format(tau_filename_dict[campaign]),
        )
        jsonFile_MuSF = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.MuTRG_SF_jsonPath.format(
                pog_folder_names["MUO"][campaign]
            ),
        )
        # 2025Prompt muon_Z.json.gz omits *_DATAeff/*_MCeff but shares Summer24 MC and the
        # identical (eta, pt) bin grid with 2024_Summer24.
        jsonFile_MuMCeff = (
            os.path.join(
                os.environ["ANALYSIS_PATH"],
                TrigCorrProducer.MuTRG_SF_jsonPath.format(
                    pog_folder_names["MUO"]["2024_Summer24"]
                ),
            )
            if campaign in ("2025_Summer24", "2026_Summer24")
            else ""
        )
        jsonFile_TauJet = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.TaujetTRG_jsonPath.format(tau_filename_dict[campaign]),
        )
        jsonFile_muTau = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.muTauTRG_jsonPath.format(tau_filename_dict[campaign]),
        )
        jsonFile_eTau = os.path.join(
            os.environ["ANALYSIS_PATH"],
            TrigCorrProducer.eTauTRG_jsonPath.format(tau_filename_dict[campaign]),
        )

        declareProviderHeader("triggersRun3.h")
        self.year = campaign.split("_")[0]
        if campaign.endswith("Summer22"):
            self.year = campaign.split("_")[0] + "Re-recoBCD"
        if campaign.endswith("Summer22EE"):
            self.year = campaign.split("_")[0] + "Re-recoE+PromptFG"
        if campaign.endswith("Summer23"):
            self.year = campaign.split("_")[0] + "PromptC"
        if campaign.endswith("Summer23BPix"):
            self.year = campaign.split("_")[0] + "PromptD"
        if campaign.endswith("Summer24"):
            self.year = campaign.split("_")[0] + "Prompt"
        # 2025 electron HLT JSON is the 2024 file; evaluate with that year's key.
        self.ele_year = (
            "2024Prompt"
            if campaign.startswith("2025") or campaign.startswith("2026")
            else self.year
        )
        # Local CrossEleTau JSONs are still the 2023 HLepRare files.
        self.cross_ele_year = (
            "2023PromptD" if campaign.endswith("Summer24") else self.ele_year
        )

        mu_trg_key_mc, mu_trg_key_data = None, None
        ele_trg_key_mc, ele_trg_key_data = None, None

        # bbWW uses singleIsoMu and singleEleWpTight names
        if "singleIsoMu" in self.trigger_dict.keys():
            mu_trg_key_mc = self._json_trg_key(
                self.trigger_dict["singleIsoMu"]["legs"][0], campaign
            ).format("MC")
            mu_trg_key_data = self._json_trg_key(
                self.trigger_dict["singleIsoMu"]["legs"][0], campaign
            ).format("DATA")
        if "singleEleWpTight" in self.trigger_dict.keys():
            ele_trg_key_mc = self._json_trg_key(
                self.trigger_dict["singleEleWpTight"]["legs"][0], campaign
            ).format("Mc")
            ele_trg_key_data = self._json_trg_key(
                self.trigger_dict["singleEleWpTight"]["legs"][0], campaign
            ).format("Data")

        # Now bbtautau keys
        mutau_trg_key_mc, mutau_trg_key_data = None, None
        tau_trg_key = None
        jet_trg_key = None
        self.mu_trg_sf_wps = None
        if "singleMu" in self.trigger_dict.keys():
            key_tmpl = self._json_trg_key(
                self.trigger_dict["singleMu"]["legs"][0], campaign
            )
            wp_cfg = config.get("muonID_WP_for_triggerSF", "Medium")
            if isinstance(wp_cfg, (list, tuple)):
                if len(wp_cfg) == 0:
                    raise ValueError(
                        "muonID_WP_for_triggerSF list must contain at least one working point."
                    )
                self.mu_trg_sf_wps = [
                    (wp, key_tmpl.format(MuIDWP=wp, DataMC="MC")) for wp in wp_cfg
                ]
                primary_wp = wp_cfg[0]
            else:
                primary_wp = wp_cfg
            mu_trg_key_mc = key_tmpl.format(MuIDWP=primary_wp, DataMC="MC")
            mu_trg_key_data = key_tmpl.format(MuIDWP=primary_wp, DataMC="DATA")
        if "singleEle" in self.trigger_dict.keys():
            ele_trg_key_mc = self._json_trg_key(
                self.trigger_dict["singleEle"]["legs"][0], campaign
            ).format("Mc")
            ele_trg_key_data = self._json_trg_key(
                self.trigger_dict["singleEle"]["legs"][0], campaign
            ).format("Data")
        if "mutau" in self.trigger_dict.keys():
            mutau_trg_key_mc = self._json_trg_key(
                self.trigger_dict["mutau"]["legs"][0], campaign
            ).format("MC")
            mutau_trg_key_data = self._json_trg_key(
                self.trigger_dict["mutau"]["legs"][0], campaign
            ).format("DATA")
        if "ditau" in self.trigger_dict.keys():
            tau_trg_key = self._json_trg_key(
                self.trigger_dict["ditau"]["legs"][0], campaign
            )
        if "ditaujet" in self.trigger_dict.keys():
            jet_trg_key = self._json_trg_key(
                self.trigger_dict["ditaujet"]["legs"][1], campaign
            )

        self.mu_trg_key_mc = mu_trg_key_mc
        self.mu_uses_sf_file = bool(
            mu_trg_key_mc is not None and not str(mu_trg_key_mc).endswith("eff")
        )
        self.provider = CppProvider(
            "correction::TrigCorrProvider",
            jsonFile_Mu,
            jsonFile_e,
            jsonFile_Tau,
            jsonFile_TauJet,
            jsonFile_eTau,
            jsonFile_muTau,
            # a missing key reaches the provider as "None", which it treats as absent
            str(mu_trg_key_mc),
            str(mu_trg_key_data),
            str(mutau_trg_key_mc),
            str(mutau_trg_key_data),
            str(ele_trg_key_mc),
            str(ele_trg_key_data),
            str(tau_trg_key),
            str(jet_trg_key),
            campaign,
            jsonFile_MuSF,
            jsonFile_MuMCeff if self.mu_uses_sf_file else "",
        )
        print("TrigCorrProducer initialized")

    def getSF(
        self,
        df,
        trigger_names,
        lepton_legs,
        return_variations,
        isCentral,
        extraFormat={},
    ):
        SF_branches = []
        legs_to_be = {
            "singleIsoMu": ["mu", "mu"],
            "singleEleWpTight": ["e", "e"],
            "ditau": ["tau", "tau"],
            "singleMu": ["mu", "mu"],
            "singleEle": ["e", "e"],
        }
        for trg_name in [
            "singleEleWpTight",
            "singleIsoMu",
            "singleEle",
            "singleMu",
            "ditau",
        ]:
            if trg_name not in trigger_names:
                continue
            sf_sources = (
                TrigCorrProducer.SFSources[trg_name] if return_variations else []
            )
            for leg_idx, leg_name in enumerate(lepton_legs):
                applyTrgBranch_name = f"{trg_name}_{leg_name}_ApplyTrgSF"
                leg_to_be = legs_to_be[trg_name][leg_idx]
                legType = f"{leg_name}_legType"
                legType = getLegTypeString(df, legType)
                df = df.Define(
                    applyTrgBranch_name,
                    f"""{legType} == Leg::{leg_to_be} && HLT_{trg_name} && {leg_name}_HasMatching_{trg_name}""",
                )
                for source in [central] + sf_sources:
                    for scale in getScales(source):
                        if source == central and scale != central:
                            continue
                        if not isCentral and scale != central:
                            continue
                        syst_name = getSystName(source, scale)
                        # the trigCorr dictionary below is due to different analysis having different trigger names for muon and electron.
                        trigCorr_dict = {
                            "singleIsoMu": "singleIsoMu",
                            "singleEleWpTight": "singleEleWpTight",
                            "ditau": "ditau",
                            "singleMu": "singleIsoMu",
                            "singleEle": "singleEleWpTight",
                        }
                        leg_p4 = f"{leg_name}_p4"
                        if "pt" in extraFormat.keys() and extraFormat["pt"] not in (
                            "",
                            "pt",
                        ):
                            leg_p4 += f"""_{extraFormat["pt"]}"""
                        if trg_name == "singleMu" and self.mu_trg_sf_wps is not None:
                            clamp_str = "false" if isCentral else "true"
                            for wp, corr_key in self.mu_trg_sf_wps:
                                suffix = f"{trg_name}_{wp}_{syst_name}"
                                branch_name = f"weight_{leg_name}_TrgSF_{suffix}"
                                branch_central = f"weight_{leg_name}_TrgSF_{trg_name}_{wp}_{getSystName(central, central)}"
                                df = df.Define(
                                    f"{branch_name}_double",
                                    f"""{applyTrgBranch_name} ? {self.provider.ref}->getSF_singleIsoMu_key(
                                            {leg_p4}, "{corr_key}", ::correction::UncScale::{scale}, {clamp_str} ) : 1.f""",
                                )
                                if scale != central:
                                    df = df.Define(
                                        f"{branch_name}_rel",
                                        f"static_cast<float>({branch_name}_double/{branch_central})",
                                    )
                                    branch_name += "_rel"
                                else:
                                    df = df.Define(
                                        f"{branch_name}",
                                        f"static_cast<float>({branch_name}_double)",
                                    )
                                SF_branches.append(f"{branch_name}")
                            continue
                        suffix = f"{trg_name}_{syst_name}"
                        branch_name = f"weight_{leg_name}_TrgSF_{suffix}"
                        branch_central = f"weight_{leg_name}_TrgSF_{trg_name}_{getSystName(central,central)}"
                        # for tau trigger sf, selecting SF for the time being as a corrtype, rather than eff_data/eff_mc
                        if trg_name == "ditau":
                            df = df.Define(
                                f"{branch_name}_double",
                                f"""{applyTrgBranch_name} ? {self.provider.ref}->getSF_{trigCorr_dict[trg_name]}(
                                        {leg_p4},"{self.year}",{leg_name}_decayMode, "{trigCorr_dict[trg_name]}", "Medium", "sf", ::correction::TrigCorrProvider::UncSource::{source}, ::correction::UncScale::{scale} ) : 1.f""",
                            )
                        else:
                            trg_year = (
                                self.ele_year
                                if trg_name in ("singleEle", "singleEleWpTight")
                                else self.year
                            )
                            # Shifted trees may push a muon fractionally past a bin edge.
                            clamp_arg = (
                                f", {'false' if isCentral else 'true'}"
                                if trigCorr_dict[trg_name] == "singleIsoMu"
                                else ""
                            )
                            df = df.Define(
                                f"{branch_name}_double",
                                f"""{applyTrgBranch_name} ? {self.provider.ref}->getSF_{trigCorr_dict[trg_name]}(
                                        {leg_p4},"{trg_year}", ::correction::TrigCorrProvider::UncSource::{source}, ::correction::UncScale::{scale}{clamp_arg} ) : 1.f""",
                            )
                        if scale != central:
                            df = df.Define(
                                f"{branch_name}_rel",
                                f"static_cast<float>({branch_name}_double/{branch_central})",
                            )
                            branch_name += "_rel"
                        else:
                            df = df.Define(
                                f"{branch_name}",
                                f"static_cast<float>({branch_name}_double)",
                            )
                        SF_branches.append(f"{branch_name}")
        return df, SF_branches

    def getEff(
        self,
        df,
        trigger_names,
        offline_legs,
        trigger_dict,
        isCentral=True,
        return_variations=True,
        extraFormat={},
    ):
        ch_trg = self.config.get("triggers", {})
        tauwps = self.config.get("deepTauWPs", {})
        VSjetWP = {}
        for ch in ch_trg:
            for trg in ch_trg[ch]:
                if ch in tauwps.keys():
                    VSjetWP[trg] = tauwps[ch]["VSjet"]
                else:
                    VSjetWP[trg] = "placeholder"
        SF_branches = []
        for trg_name in trigger_names:
            if not trigger_dict[trg_name].get("apply_corrections", True):
                continue
            trigger_legs = trigger_dict[trg_name]["legs"]
            for trg_leg_idx, trg_leg in enumerate(trigger_legs):
                electron_input = trigger_dict[trg_name]["legs"][trg_leg_idx][
                    "jsonTRGcorrection_elepath"
                ]
                legtype_query = re.search(
                    r"{obj}_legType == Leg::\w+",
                    trg_leg["offline_obj"]["cut"],
                )
                # Extract the leg type (e.g., 'mu') from the string "{obj}_legType == Leg::mu"
                legtype_value = None
                match = (
                    re.search(r"Leg::(\w+)", legtype_query.group(0))
                    if legtype_query
                    else None
                )
                legtype_value = match.group(1) if match else None
                for leg_idx, leg_name in enumerate(offline_legs):
                    applyTrgBranch_name = (
                        f"{trg_name}_{leg_name}_triggerleg{trg_leg_idx+1}_ApplyTrgSF"
                    )
                    # Evaluate per-leg trigger efficiencies from offline acceptance only
                    # (never gated on HLT_<path> or <leg>_HasMatching_<path>) so OR-trigger
                    # combinations remain unbiased; legs outside offline acceptance have eff = 0.
                    query = trg_leg["offline_obj"]["cut"].format(
                        obj=leg_name, **extraFormat
                    )
                    leg_type_col = f"{leg_name}_legType"
                    if leg_type_col in query:
                        query = query.replace(
                            leg_type_col, getLegTypeString(df, leg_type_col)
                        )
                    df = df.Define(applyTrgBranch_name, f"""{query}""")
                    leg_p4 = f"{leg_name}_p4"
                    if "pt" in extraFormat and extraFormat["pt"] not in ("", "pt"):
                        leg_p4 += f"_{extraFormat['pt']}"
                    if trg_name in ("singleMu", "singleIsoMu") and self.mu_uses_sf_file:
                        clamp_str = "false" if isCentral else "true"
                        wp_entries = (
                            [
                                (f"_{wp}", corr_key)
                                for wp, corr_key in self.mu_trg_sf_wps
                            ]
                            if self.mu_trg_sf_wps is not None
                            else [("", self.mu_trg_key_mc)]
                        )
                        scales = (
                            getScales(None)
                            if (isCentral and return_variations)
                            else [central]
                        )
                        for wp_tag, corr_key in wp_entries:
                            for scale in scales:
                                for mc_or_data in ["data", "mc"]:
                                    if mc_or_data == "mc" and scale != central:
                                        continue
                                    eff = f"eff_{mc_or_data}_{leg_name}_{trg_name}{wp_tag}_triggerleg_{legtype_value}_{scale}"
                                    df = df.Define(
                                        eff,
                                        f"""{applyTrgBranch_name} ? {self.provider.ref}->getEff_singleIsoMu_key({leg_p4}, "{corr_key}", ::correction::UncScale::{scale}, "{mc_or_data}", {clamp_str}) : 0.f""",
                                    )
                                    SF_branches.append(eff)
                        continue
                    for scale in getScales(None):
                        for mc_or_data in ["data", "mc"]:
                            eff = f"eff_{mc_or_data}_{leg_name}_{trg_name}_triggerleg_{legtype_value}_{scale}"
                            func_trg = (
                                "singleEle"
                                if trg_name == "singleEleWpTight"
                                else trg_name
                            )
                            func_name = "getEff_" + func_trg
                            if len(trigger_legs) > 1 and legtype_value != None:
                                func_name += f"_leg_{legtype_value}"
                            if legtype_value == "e":
                                trg_year = (
                                    self.ele_year
                                    if trg_name in ("singleEle", "singleEleWpTight")
                                    else self.cross_ele_year
                                )
                            else:
                                trg_year = self.year
                            decay_mode_arg = (
                                "0"
                                if func_name in ("getEff_singleEle", "getEff_singleMu")
                                else f"{leg_name}_decayMode"
                            )
                            clamp_arg = (
                                f", {'false' if isCentral else 'true'}"
                                if func_name == "getEff_singleMu"
                                else ""
                            )
                            args = f""" {leg_p4}, {decay_mode_arg}, "{trg_year}", "{trg_name}", "{electron_input}", "{VSjetWP[trg_name]}", ::correction::TrigCorrProvider::UncSource::{central}, ::correction::UncScale::{scale}, "{mc_or_data}"{clamp_arg} """
                            df = df.Define(
                                eff,
                                f"""{applyTrgBranch_name} ? {self.provider.ref}->{func_name}({args}) : 0.f """,
                            )
                            SF_branches.append(eff)
        return df, SF_branches
