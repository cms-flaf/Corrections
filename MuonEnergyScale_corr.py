import os
import urllib.request
from .CorrectionsCore import *
from FLAF.Common.Utilities import DeclareHeader


class MuonEnergyScaleProducer:
    # jsonPath = "Corrections/data/MUO/MuonScaRe/{}.json.gz"
    # jsonPath = "/cvmfs/cms-griddata.cern.ch/cat/metadata/MUO/{}/latest/muon_scalesmearing.json.gz"
    jsonPath_VXBS = "Corrections/data/MUO/MuonScaRe/{}/muon_scalesmearing_VXBS.json.gz"  # tmp patch because currently VXBS ScaRe are copied from /afs/cern.ch/user/f/ferrico/cmsonly/JSON_VXBS/
    jsonPath = "Corrections/data/MUO/MuonScaRe/{}/muon_scalesmearing.json.gz"  # tmp patch because currently VXBS ScaRe are copied from /afs/cern.ch/user/f/ferrico/cmsonly/JSON/
    # Default: one combined source, scale and resolution varied together (ScaRe). With
    # split_scale_resolution, the two independent MUO uncertainties (MuScale, MuRes) instead.
    uncSources_combined = ["ScaRe"]
    uncSources_split = ["MuScale", "MuRes"]

    def __init__(
        self,
        campaign,
        isData,
        pt_for_ScaRe,
        return_variations=True,
        apply_scare=True,
        apply_fsr_recovery=True,
        id_selection="Muon_looseId",
        split_scale_resolution=False,
        fsr_min_pt=2.0,
        fsr_max_dR=0.4,
        fsr_max_relIso03=1.8,
        bsConstrainedChi2_max=30.0,
    ):
        if pt_for_ScaRe not in ("nano", "bsConstrainedPt", "hybrid"):
            raise ValueError(
                f"Unsupported pt_for_ScaRe='{pt_for_ScaRe}'; expected 'nano', 'bsConstrainedPt', or 'hybrid'."
            )
        self.campaign = campaign
        self.pt_for_ScaRe = pt_for_ScaRe
        self.apply_scare = apply_scare
        self.apply_fsr_recovery = apply_fsr_recovery
        self.id_selection = id_selection
        self.uncSources = (
            MuonEnergyScaleProducer.uncSources_split
            if split_scale_resolution
            else MuonEnergyScaleProducer.uncSources_combined
        )
        self.fsr_min_pt = float(fsr_min_pt)
        self.fsr_max_dR = float(fsr_max_dR)
        self.fsr_max_relIso03 = float(fsr_max_relIso03)
        self.bsConstrainedChi2_max = float(bsConstrainedChi2_max)
        jsonFile_path = MuonEnergyScaleProducer.jsonPath.format(
            pog_folder_names["MUO"][campaign]
        )
        jsonFile_path_VXBS = MuonEnergyScaleProducer.jsonPath_VXBS.format(
            pog_folder_names["MUO"][campaign]
        )
        self.isData = isData
        self.return_variations = return_variations
        jsonFile = os.path.join(os.environ["ANALYSIS_PATH"], jsonFile_path)
        jsonFile_VXBS = os.path.join(os.environ["ANALYSIS_PATH"], jsonFile_path_VXBS)
        DeclareHeader(os.environ["ANALYSIS_PATH"] + "/FLAF/include/Utilities.h")
        declareProviderHeader("MuonScaReProvider.h")
        declareProviderHeader("MuonFsrRecoveryProvider.h")
        self.provider = CppProvider(
            "correction::MuonScaReCorrProvider", jsonFile, jsonFile_VXBS
        )

    def _apply_fsr(self, df, pre_fsr_branch, fsr_branch, iso_branch=None):
        df = df.Define(
            fsr_branch,
            f"""::correction::MuonFsrRecoveryProvider::fsr_corrected_p4(v_ops::pt({pre_fsr_branch}), v_ops::eta({pre_fsr_branch}), v_ops::phi({pre_fsr_branch}), v_ops::mass({pre_fsr_branch}), Muon_fsrPhotonIdx, FsrPhoton_pt, FsrPhoton_eta, FsrPhoton_phi, FsrPhoton_dROverEt2, FsrPhoton_relIso03, FsrPhoton_electronIdx, {self.fsr_min_pt}f, {self.fsr_max_dR}f, {self.fsr_max_relIso03}f)""",
        )
        if iso_branch is not None:
            df = df.Define(
                iso_branch,
                f"""::correction::MuonFsrRecoveryProvider::fsr_corrected_pfRelIso04(v_ops::pt({pre_fsr_branch}), v_ops::eta({pre_fsr_branch}), v_ops::phi({pre_fsr_branch}), v_ops::pt(Muon_p4_{nano}), Muon_pfRelIso04_all, Muon_fsrPhotonIdx, FsrPhoton_pt, FsrPhoton_eta, FsrPhoton_phi, FsrPhoton_dROverEt2, FsrPhoton_relIso03, FsrPhoton_electronIdx, {self.fsr_min_pt}f, {self.fsr_max_dR}f, {self.fsr_max_relIso03}f)""",
            )
        return df

    def getP4Variations(self, df, source_dict):
        sources = [central]
        if not self.isData and self.apply_scare:
            sources += self.uncSources
        for source in sources:
            updateSourceDict(source_dict, source, "Muon")
            for scale in getScales(source):
                syst_name = getSystName(source, scale)
                if self.pt_for_ScaRe == "hybrid":
                    pre_fsr_branch = (
                        f"Muon_p4_preFSR_{syst_name}"
                        if self.apply_fsr_recovery
                        else f"Muon_p4_{syst_name}"
                    )
                    if self.apply_scare:
                        df = df.Define(
                            pre_fsr_branch,
                            f"""{self.provider.ref}->getES_hybrid({self.id_selection}, v_ops::pt(Muon_p4_nano), Muon_bsConstrainedPt, Muon_bsConstrainedChi2, v_ops::eta(Muon_p4_nano), v_ops::phi(Muon_p4_nano), v_ops::mass(Muon_p4_nano), Muon_charge, Muon_nTrackerLayers, isData, static_cast<int64_t>(event), static_cast<int64_t>(luminosityBlock), ::correction::MuonScaReCorrProvider::UncSource::{source}, ::correction::UncScale::{scale}, {self.bsConstrainedChi2_max}f)""",
                        )
                    else:
                        df = df.Define(
                            pre_fsr_branch,
                            f"""GetP4(ROOT::VecOps::Where(Muon_bsConstrainedChi2 >= 0.f && Muon_bsConstrainedChi2 < {self.bsConstrainedChi2_max}f && Muon_bsConstrainedPt > 0.f, Muon_bsConstrainedPt, Muon_pt), Muon_eta, Muon_phi, Muon_mass, Muon_idx)""",
                        )
                    # Propagate only the ScaRe shift (not FSR photons already in PF MET) to MET.
                    df = df.Define(
                        f"Muon_p4_{syst_name}_delta",
                        f"{pre_fsr_branch} - Muon_p4_{nano}",
                    )
                    if self.apply_fsr_recovery:
                        df = self._apply_fsr(
                            df,
                            pre_fsr_branch,
                            f"Muon_p4_{syst_name}",
                            iso_branch=f"Muon_pfRelIso04_all_fsrCorr_{syst_name}",
                        )
                    continue

                for suffix in ["nano", "bsConstrainedPt"]:
                    p4 = f"Muon_p4_{suffix}"
                    is_primary = suffix == self.pt_for_ScaRe
                    scare_branch = (
                        (
                            f"Muon_p4_preFSR_{syst_name}"
                            if self.apply_fsr_recovery
                            else f"Muon_p4_{syst_name}"
                        )
                        if is_primary
                        else f"Muon_p4_{syst_name}_{suffix}"
                    )
                    use_VXBS = "true" if suffix == "bsConstrainedPt" else "false"
                    if self.apply_scare:
                        df = df.Define(
                            scare_branch,
                            f"""{self.provider.ref}->getES({self.id_selection}, v_ops::pt({p4}), v_ops::eta({p4}), v_ops::phi({p4}), v_ops::mass({p4}), Muon_charge, Muon_nTrackerLayers, isData, static_cast<int64_t>(event), static_cast<int64_t>(luminosityBlock), ::correction::MuonScaReCorrProvider::UncSource::{source}, ::correction::UncScale::{scale}, {use_VXBS})""",
                        )
                        p4 = scare_branch
                        if is_primary:
                            df = df.Define(
                                f"Muon_p4_{syst_name}_delta",
                                f"{scare_branch} - Muon_p4_{nano}",
                            )
                        else:
                            df = df.Define(
                                f"{scare_branch}_delta",
                                f"{scare_branch} - Muon_p4_{nano}",
                            )
                    elif is_primary:
                        df = df.Define(scare_branch, p4)
                        df = df.Define(
                            f"Muon_p4_{syst_name}_delta",
                            f"{p4} - Muon_p4_{nano}",
                        )
                    if self.apply_fsr_recovery:
                        fsr_branch = (
                            f"Muon_p4_{syst_name}"
                            if is_primary
                            else f"Muon_p4_FSR_{syst_name}_{suffix}"
                        )
                        iso_branch = (
                            f"Muon_pfRelIso04_all_fsrCorr_{syst_name}"
                            if is_primary
                            else None
                        )
                        df = self._apply_fsr(df, p4, fsr_branch, iso_branch=iso_branch)

        return df, source_dict
