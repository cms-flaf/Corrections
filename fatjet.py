import os
from .CorrectionsCore import *


class FatJetCorrProducer:
    base_file_path = os.path.join(
        os.environ["ANALYSIS_PATH"], "Corrections/data/AK8Jet/bbWW"
    )
    fatjet_corr_dict = {
        "particleNetWithMass_HbbvsQCD": {
            "file_name": {
                "2022_Summer22": os.path.join(
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2022_preEE.json.gz",
                ),
                "2022_Summer22EE": os.path.join(
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2022_postEE.json.gz",
                ),
                "2023_Summer23": os.path.join(
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2023_preBPix.json.gz",
                ),
                "2023_Summer23BPix": os.path.join(
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2023_postBPix.json.gz",
                ),
                # dedicated 2024 AK8 SFs are not published yet
                "2024_Summer24": os.path.join(
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2023_postBPix.json.gz",
                ),
                "2025_Summer24": os.path.join(
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2023_postBPix.json.gz",
                ),
                "2026_Summer24": os.path.join(  # placeholder
                    base_file_path,
                    "ak8_sf_corrections_bbww_combined_2023_postBPix.json.gz",
                ),
            },
            "keys_bb": {
                "2022_Summer22": "HHbbww_2022_preEE_SF_bb",
                "2022_Summer22EE": "HHbbww_2022_postEE_SF_bb",
                "2023_Summer23": "HHbbww_2023_preBPix_SF_bb",
                "2023_Summer23BPix": "HHbbww_2023_postBPix_SF_bb",
                "2024_Summer24": "HHbbww_2023_postBPix_SF_bb",
                "2025_Summer24": "HHbbww_2023_postBPix_SF_bb",
                "2026_Summer24": "HHbbww_2023_postBPix_SF_bb",  # placeholder
            },
            "keys_cc": {
                "2022_Summer22": "HHbbww_2022_preEE_SF_cc",
                "2022_Summer22EE": "HHbbww_2022_postEE_SF_cc",
                "2023_Summer23": "HHbbww_2023_preBPix_SF_cc",
                "2023_Summer23BPix": "HHbbww_2023_postBPix_SF_cc",
                "2024_Summer24": "HHbbww_2023_postBPix_SF_cc",
                "2025_Summer24": "HHbbww_2023_postBPix_SF_cc",
                "2026_Summer24": "HHbbww_2023_postBPix_SF_cc",  # placeholder
            },
        }
    }

    # Light-flavour mistag SF (hadronFlavour not 4 or 5) of the same tagger, HH_bbWW#264. Opt-in with
    # light_mistag: true in the fatjet correction config. Placeholder 1 +- 100% per pT bin, see
    # data/AK8Jet/bbWW/make_light_mistag_json.py. It has its own columns (weight_FatJetLightSF_*):
    # the analysis applies it to every MC process, the H->bb / H->cc SF only to resonant ones.
    light_file = os.path.join(base_file_path, "ak8_light_mistag_sf_bbww.json")
    light_keys = {
        "2022_Summer22": "HHbbww_2022_preEE_SF_light",
        "2022_Summer22EE": "HHbbww_2022_postEE_SF_light",
        "2023_Summer23": "HHbbww_2023_preBPix_SF_light",
        "2023_Summer23BPix": "HHbbww_2023_postBPix_SF_light",
        "2024_Summer24": "HHbbww_2023_postBPix_SF_light",
        "2025_Summer24": "HHbbww_2023_postBPix_SF_light",
        "2026_Summer24": "HHbbww_2023_postBPix_SF_light",  # placeholder
    }
    light_Sources = [
        "light_pt200to300",
        "light_pt300to350",
        "light_pt350to425",
        "light_pt425toInf",
    ]

    fatjet_Sources = ["Hbb", "Hcc", "tau21"]

    def __init__(
        self, campaign, ana, tagger, fatjetName, isData=False, light_mistag=False
    ):
        # ana input for future, if other analyses will use separate corrections
        self.isData = isData
        self.fatjetName = fatjetName

        this_dict = self.fatjet_corr_dict[tagger]
        file_nameID = this_dict["file_name"][campaign]
        bb_key = this_dict["keys_bb"][campaign]
        cc_key = this_dict["keys_cc"][campaign]

        self.light_mistag = light_mistag
        declareProviderHeader("fatjet.h")
        if light_mistag:
            self.provider = CppProvider(
                "correction::FatJetCorrProvider",
                file_nameID,
                bb_key,
                cc_key,
                self.light_file,
                self.light_keys[campaign],
            )
        else:
            self.provider = CppProvider(
                "correction::FatJetCorrProvider", file_nameID, bb_key, cc_key
            )

        self.campaign = campaign
        self.columns = {}

    def getSF(self, df, isCentral, return_variations):
        sf_sources = [central]
        if isCentral and return_variations:
            sf_sources += FatJetCorrProducer.fatjet_Sources
        SF_branches = []
        syst_name_central = getSystName(central, central)
        branch_central = f"""weight_FatJetSF_{syst_name_central}"""
        for source in sf_sources:
            for scale in getScales(source):
                syst_name = getSystName(source, scale)
                branch_name = f"weight_FatJetSF_{syst_name}"

                df = df.Define(
                    f"{branch_name}",
                    f"""{self.provider.ref}->get_SF({self.fatjetName}_isValid,
                            {self.fatjetName}_pt, {self.fatjetName}_hadronFlavour,
                            ::correction::FatJetCorrProvider::UncSource::{source},
                            ::correction::UncScale::{scale})""",
                )

                if scale != central:
                    branch_name_final = branch_name + "_rel"
                    df = df.Define(
                        branch_name_final,
                        f"({branch_name}/{branch_central})",
                    )
                else:
                    branch_name_final = branch_name

                SF_branches.append(branch_name_final)
        if self.light_mistag:
            df, light_branches = self.getLightSF(df, isCentral, return_variations)
            SF_branches.extend(light_branches)
        return df, SF_branches

    def getLightSF(self, df, isCentral, return_variations):
        sf_sources = [central]
        if isCentral and return_variations:
            sf_sources += FatJetCorrProducer.light_Sources
        SF_branches = []
        branch_central = f"weight_FatJetLightSF_{getSystName(central, central)}"
        for source in sf_sources:
            for scale in getScales(source):
                branch_name = f"weight_FatJetLightSF_{getSystName(source, scale)}"
                df = df.Define(
                    branch_name,
                    f"""{self.provider.ref}->get_light_SF({self.fatjetName}_isValid,
                            {self.fatjetName}_pt, {self.fatjetName}_hadronFlavour,
                            ::correction::FatJetCorrProvider::UncSource::{source},
                            ::correction::UncScale::{scale})""",
                )
                if scale != central:
                    branch_name_final = branch_name + "_rel"
                    df = df.Define(
                        branch_name_final, f"({branch_name}/{branch_central})"
                    )
                else:
                    branch_name_final = branch_name
                SF_branches.append(branch_name_final)
        return df, SF_branches
