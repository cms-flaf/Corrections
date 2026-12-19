"""Unit tests for signed-eta muon ID/trigger SFs, official muon_Z trigger SF loading,
FSR recovery (including NanoAODv15 int16 indices, relIso03 cut, and FSR-subtracted isolation),
hybrid BSC/Nano ScaRe, 64-bit event numbers, and 2024/2025 JERC + regrouped JES keys.

Needs the analysis environment (ROOT, correctionlib, FLAF_PATH) and /cvmfs.
"""

import math
import os
import subprocess
import sys
import unittest

repo = os.path.dirname(os.path.abspath(__file__))
_sys_path = list(sys.path)
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, os.path.dirname(repo))

import correctionlib
import ROOT

from Corrections.CorrectionsCore import pog_folder_names
from Corrections.jet import JetCorrProducer
from Corrections.JetVetoMap import JetVetoMapProvider
from Corrections.mu import MuCorrProducer
from Corrections.MuonEnergyScale_corr import MuonEnergyScaleProducer
from Corrections.triggersRun3 import TrigCorrProducer
from FLAF.Common.Utilities import WorkingPointsMuonID, generate_enum_class

sys.path = _sys_path


def _setup_root():
    flags = subprocess.run(
        ["correction", "config", "--cflags", "--ldflags"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.split()
    lib_dir, lib_name = None, None
    for flag in flags:
        if flag.startswith("-I"):
            ROOT.gInterpreter.AddIncludePath(flag[2:])
        elif flag.startswith("-L"):
            lib_dir = flag[2:]
        elif flag.startswith("-l"):
            lib_name = flag[2:]
    ROOT.gSystem.Load(os.path.join(lib_dir, f"lib{lib_name}.so"))
    ROOT.gInterpreter.Declare(
        f'#include "{os.environ["FLAF_PATH"]}/include/AnalysisTools.h"'
    )
    ROOT.gInterpreter.Declare(generate_enum_class(WorkingPointsMuonID))


class TestMuonAndJetSyncFixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)

    def test_muon_id_sf_uses_signed_eta(self):
        mu_prod = MuCorrProducer(era="Run3_2024", columns={})
        cset = correctionlib.CorrectionSet.from_file(
            f"/cvmfs/cms-griddata.cern.ch/cat/metadata/MUO/{pog_folder_names['MUO']['2024_Summer24']}/latest/muon_Z.json.gz"
        )
        ref_pos = cset["NUM_MediumID_DEN_TrackerMuons"].evaluate(1.5, 45.0, "nominal")
        ref_neg = cset["NUM_MediumID_DEN_TrackerMuons"].evaluate(-1.5, 45.0, "nominal")
        self.assertNotAlmostEqual(ref_pos, ref_neg, places=5)

        df = ROOT.RDataFrame(1)
        df = df.Define("p4_pos", "LorentzVectorM(45.f, 1.5f, 0.2f, 0.10566f)")
        df = df.Define("p4_neg", "LorentzVectorM(45.f, -1.5f, 0.2f, 0.10566f)")
        for tag in ("pos", "neg"):
            df = df.Define(
                f"sf_{tag}",
                f"{mu_prod.provider.ref}->getMuonSF(p4_{tag}, 0.05f, true, 0.05f, false, true, true,"
                " ::correction::MuCorrProvider::UncSource::NUM_MediumID_DEN_TrackerMuons,"
                " ::correction::UncScale::Central, false)",
            )
        sf_pos = float(df.Take["float"]("sf_pos").GetValue()[0])
        sf_neg = float(df.Take["float"]("sf_neg").GetValue()[0])
        self.assertAlmostEqual(sf_pos, ref_pos, places=6)
        self.assertAlmostEqual(sf_neg, ref_neg, places=6)

    def test_trigger_sf_uses_official_2024_signed_eta_and_multi_wp(self):
        trig_dict = {
            "singleMu": {
                "legs": [
                    {
                        "jsonTRGcorrection_key": {
                            "2024_Summer24": "NUM_IsoMu24_DEN_CutBasedId{MuIDWP}_and_PFIso{MuIDWP}"
                        }
                    }
                ]
            }
        }
        trig_prod = TrigCorrProducer(
            "2024_Summer24",
            {"muonID_WP_for_triggerSF": ["Medium", "Tight"]},
            trig_dict,
        )
        cset = correctionlib.CorrectionSet.from_file(
            f"/cvmfs/cms-griddata.cern.ch/cat/metadata/MUO/{pog_folder_names['MUO']['2024_Summer24']}/latest/muon_Z.json.gz"
        )
        ref_med_pos = cset["NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoMedium"].evaluate(
            1.5, 45.0, "nominal"
        )
        ref_med_neg = cset["NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoMedium"].evaluate(
            -1.5, 45.0, "nominal"
        )
        ref_tight_neg = cset["NUM_IsoMu24_DEN_CutBasedIdTight_and_PFIsoTight"].evaluate(
            -1.5, 28.0, "nominal"
        )
        self.assertGreater(abs(ref_med_pos - ref_med_neg), 0.01)

        df = ROOT.RDataFrame(1)
        df = df.Define("mu1_legType", "static_cast<int>(Leg::mu)")
        df = df.Define("mu2_legType", "static_cast<int>(Leg::mu)")
        df = df.Define("HLT_singleMu", "true")
        df = df.Define("mu1_HasMatching_singleMu", "true")
        df = df.Define("mu2_HasMatching_singleMu", "true")
        df = df.Define("mu1_p4", "LorentzVectorM(45.f, 1.5f, 0.2f, 0.10566f)")
        df = df.Define("mu2_p4", "LorentzVectorM(28.f, -1.5f, -0.5f, 0.10566f)")
        df, branches = trig_prod.getSF(
            df, ["singleMu"], ["mu1", "mu2"], return_variations=True, isCentral=True
        )
        self.assertIn("weight_mu1_TrgSF_singleMu_Medium_Central", branches)
        self.assertIn("weight_mu2_TrgSF_singleMu_Tight_Central", branches)
        self.assertIn("weight_mu2_TrgSF_singleMu_Tight_IsoMu24Up_rel", branches)

        val_m1_med = float(
            df.Take["float"]("weight_mu1_TrgSF_singleMu_Medium_Central").GetValue()[0]
        )
        val_m2_tight = float(
            df.Take["float"]("weight_mu2_TrgSF_singleMu_Tight_Central").GetValue()[0]
        )
        self.assertAlmostEqual(val_m1_med, ref_med_pos, places=6)
        self.assertAlmostEqual(val_m2_tight, ref_tight_neg, places=6)

        # Verify shifted-tree clamping works for negative eta just below -2.4 and pt just below 26
        df_cl = ROOT.RDataFrame(1)
        df_cl = df_cl.Define("p4", "LorentzVectorM(25.99f, -2.4005f, 0.1f, 0.10566f)")
        df_cl = df_cl.Define(
            "sf",
            f'{trig_prod.provider.ref}->getSF_singleIsoMu_key(p4, "NUM_IsoMu24_DEN_CutBasedIdTight_and_PFIsoTight", ::correction::UncScale::Central, true)',
        )
        sf_cl = float(df_cl.Take["float"]("sf").GetValue()[0])
        self.assertGreater(sf_cl, 0.5)

    def test_fsr_recovery_short_indices_reliso_and_newiso(self):
        # Ensure headers are declared via producer
        MuonEnergyScaleProducer(
            "2024_Summer24",
            isData=False,
            pt_for_ScaRe="hybrid",
            apply_scare=True,
            apply_fsr_recovery=True,
        )
        df = ROOT.RDataFrame(1)
        # Muon 0: passes FSR (pt=50, fsr_pt=5, relIso03=1.5 < 1.8, dR=0.1 < 0.4)
        # Muon 1: fails relIso03 (relIso03=1.9 >= 1.8 — previously buggily accepted because 1.9/50 < 1.8!)
        # Muon 2: fails dR (dR=0.45 >= 0.4)
        df = df.Define("mu_pt", "RVecF{50.f, 50.f, 50.f}")
        df = df.Define("mu_pt_nano", "RVecF{49.f, 49.f, 49.f}")
        df = df.Define("mu_eta", "RVecF{0.1f, 0.1f, 0.1f}")
        df = df.Define("mu_phi", "RVecF{0.2f, 0.2f, 0.2f}")
        df = df.Define("mu_mass", "RVecF{0.10566f, 0.10566f, 0.10566f}")
        df = df.Define("mu_iso", "RVecF{0.20f, 0.20f, 0.20f}")
        # NanoAODv15 uses Short_t (int16_t) for both index branches
        df = df.Define("mu_fsrIdx", "ROOT::VecOps::RVec<Short_t>{0, 1, 2}")
        df = df.Define("fsr_pt", "RVecF{5.f, 5.f, 5.f}")
        df = df.Define("fsr_eta", "RVecF{0.1f, 0.1f, 0.55f}")
        df = df.Define("fsr_phi", "RVecF{0.3f, 0.3f, 0.2f}")
        df = df.Define("fsr_dROverEt2", "RVecF{0.004f, 0.004f, 0.004f}")
        df = df.Define("fsr_relIso03", "RVecF{1.5f, 1.9f, 1.0f}")
        df = df.Define("fsr_eIdx", "ROOT::VecOps::RVec<Short_t>{-1, -1, -1}")

        df = df.Define(
            "p4_fsr",
            "::correction::MuonFsrRecoveryProvider::fsr_corrected_p4(mu_pt, mu_eta, mu_phi, mu_mass, mu_fsrIdx, fsr_pt, fsr_eta, fsr_phi, fsr_dROverEt2, fsr_relIso03, fsr_eIdx)",
        )
        df = df.Define(
            "iso_fsr",
            "::correction::MuonFsrRecoveryProvider::fsr_corrected_pfRelIso04(mu_pt, mu_eta, mu_phi, mu_pt_nano, mu_iso, mu_fsrIdx, fsr_pt, fsr_eta, fsr_phi, fsr_dROverEt2, fsr_relIso03, fsr_eIdx)",
        )
        df = df.Define("pt_out", "v_ops::pt(p4_fsr)")
        pts = list(df.Take["RVecF"]("pt_out").GetValue()[0])
        isos = list(df.Take["RVecF"]("iso_fsr").GetValue()[0])

        # Muon 0 recovers FSR -> pt increases by ~5 GeV; Muons 1 & 2 stay at 50 GeV
        self.assertGreater(pts[0], 54.9)
        self.assertAlmostEqual(pts[1], 50.0, places=5)
        self.assertAlmostEqual(pts[2], 50.0, places=5)

        # Muon 0 iso = max(0, 0.20*49 - 5.0) / 50 = 4.8 / 50 = 0.096
        # Muons 1 & 2 iso = (0.20*49) / 50 = 0.196
        self.assertAlmostEqual(isos[0], (0.20 * 49.0 - 5.0) / 50.0, places=5)
        self.assertAlmostEqual(isos[1], (0.20 * 49.0) / 50.0, places=5)
        self.assertAlmostEqual(isos[2], (0.20 * 49.0) / 50.0, places=5)

    def test_hybrid_scare_and_64bit_event_number(self):
        scare = MuonEnergyScaleProducer(
            "2024_Summer24",
            isData=False,
            pt_for_ScaRe="hybrid",
            apply_scare=True,
            apply_fsr_recovery=False,
        )
        df = ROOT.RDataFrame(1)
        df = df.Define("id_sel", "RVecI{1, 1}")
        df = df.Define("pt_nano", "RVecF{45.f, 45.f}")
        df = df.Define("pt_bs", "RVecF{46.f, 46.f}")
        # Muon 0: chi2=5 < 30 -> uses BSC + VXBS; Muon 1: chi2=50 >= 30 -> uses Nano + regular
        df = df.Define("chi2", "RVecF{5.f, 50.f}")
        df = df.Define("eta", "RVecF{0.5f, 0.5f}")
        df = df.Define("phi", "RVecF{1.0f, 1.0f}")
        df = df.Define("mass", "RVecF{0.10566f, 0.10566f}")
        df = df.Define("charge", "RVecI{1, 1}")
        df = df.Define("nl", "RVecUC{12, 12}")
        df = df.Define("evt", "static_cast<int64_t>(4460000000LL)")
        df = df.Define(
            "p4_hyb",
            f"{scare.provider.ref}->getES_hybrid(id_sel, pt_nano, pt_bs, chi2, eta, phi, mass, charge, nl, false, evt, 100LL, ::correction::MuonScaReCorrProvider::UncSource::Central, ::correction::UncScale::Central, 30.f)",
        )
        df = df.Define(
            "p4_vxbs",
            f"{scare.provider.ref}->getES(id_sel, pt_bs, eta, phi, mass, charge, nl, false, evt, 100LL, ::correction::MuonScaReCorrProvider::UncSource::Central, ::correction::UncScale::Central, true)",
        )
        df = df.Define(
            "p4_reg",
            f"{scare.provider.ref}->getES(id_sel, pt_nano, eta, phi, mass, charge, nl, false, evt, 100LL, ::correction::MuonScaReCorrProvider::UncSource::Central, ::correction::UncScale::Central, false)",
        )
        for name in ("hyb", "vxbs", "reg"):
            df = df.Define(f"pt_{name}", f"v_ops::pt(p4_{name})")
        pt_hyb = list(df.Take["RVecF"]("pt_hyb").GetValue()[0])
        pt_vxbs = list(df.Take["RVecF"]("pt_vxbs").GetValue()[0])
        pt_reg = list(df.Take["RVecF"]("pt_reg").GetValue()[0])
        self.assertAlmostEqual(pt_hyb[0], pt_vxbs[0], places=5)
        self.assertAlmostEqual(pt_hyb[1], pt_reg[1], places=5)
        self.assertNotAlmostEqual(pt_hyb[0], pt_hyb[1], places=1)

    def test_jerc_2024_2025_and_regrouped_jes_and_64bit_event(self):
        # Verify 2024 V5 / JRV2, 2025 V3 / JRV2, 2022EE, 2023BPix regrouped JES + 64-bit event
        for campaign in (
            "2022_Summer22EE",
            "2023_Summer23BPix",
            "2024_Summer24",
            "2025_Summer24",
        ):
            jp = JetCorrProducer(
                campaign, isData=False, sample_name="VBFHto2Mu", use_regrouped=True
            )
            df = ROOT.RDataFrame(1)
            df = df.Define("pt", "RVecF{60.f}")
            df = df.Define("eta", "RVecF{2.7f}")
            df = df.Define("phi", "RVecF{0.5f}")
            df = df.Define("mass", "RVecF{8.f}")
            df = df.Define("raw", "RVecF{0.05f}")
            df = df.Define("area", "RVecF{0.5f}")
            df = df.Define("evt", "static_cast<int64_t>(4460000000LL)")
            want_phi = (
                "true" if campaign in ("2024_Summer24", "2025_Summer24") else "false"
            )
            req_run = "true" if campaign == "2023_Summer23BPix" else "false"
            df = df.Define(
                "m",
                f"{jp.provider.ref}->getShiftedP4_Jet(pt, eta, phi, mass, raw, area, 20.f, evt, true, true, {req_run}, 370000u, {want_phi}, true)",
            )
            df = df.Define(
                "pt_c",
                "m.at({::correction::JetCorrectionProvider::UncSource::Central, ::correction::UncScale::Central}).at(0).Pt()",
            )
            df = df.Define(
                "pt_hf_up",
                "m.at({::correction::JetCorrectionProvider::UncSource::HF_year, ::correction::UncScale::Up}).at(0).Pt()",
            )
            pt_c = float(df.Take["double"]("pt_c").GetValue()[0])
            pt_hf_up = float(df.Take["double"]("pt_hf_up").GetValue()[0])
            self.assertTrue(math.isfinite(pt_c) and pt_c > 0)
            self.assertTrue(math.isfinite(pt_hf_up) and pt_hf_up >= pt_c)

        # Verify 2024/2025 Data JEC + 2025 JetVetoMap instantiate cleanly
        JetCorrProducer("2024_Summer24", isData=True, sample_name="Muon0_Run2024H")
        JetCorrProducer("2025_Summer24", isData=True, sample_name="Muon0_Run2025C")
        JetVetoMapProvider("Run3_2025")

    def test_2025_trigger_sf_missing_systdown_bin_and_unshifted_muon_aux(self):
        # 2025_Summer24 official muon_Z.json.gz omits 'systdown' in bin eta in [-1.6,-1.2), pt in [30,40)
        # of NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoMedium while keeping 'nominal' and 'syst'.
        import correctionlib

        json_2025 = (
            f"/cvmfs/cms-griddata.cern.ch/cat/metadata/MUO/"
            f"{pog_folder_names['MUO']['2025_Summer24']}/latest/muon_Z.json.gz"
        )
        key = "NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoMedium"
        cset = correctionlib.CorrectionSet.from_file(json_2025)
        with self.assertRaises((IndexError, RuntimeError)):
            cset[key].evaluate(-1.4, 35.0, "systdown")
        nom = float(cset[key].evaluate(-1.4, 35.0, "nominal"))
        syst = float(cset[key].evaluate(-1.4, 35.0, "syst"))
        up_ref = float(cset[key].evaluate(-1.4, 35.0, "systup"))
        self.assertAlmostEqual(up_ref, nom + syst, places=7)

        trig_dict = {
            "singleMu": {
                "legs": [
                    {
                        "offline_obj": {"type": "Muon"},
                        "jsonTRGcorrection_key": {"2025_Summer24": key},
                    }
                ]
            }
        }
        trg = TrigCorrProducer(
            "2025_Summer24",
            {
                "trigger_dict": trig_dict,
                "corrections": {
                    "trigger": {
                        "mode": "SF",
                        "muonID_WP_for_triggerSF": ["Medium"],
                    }
                },
            },
            trig_dict,
        )
        df = ROOT.RDataFrame(1)
        df = df.Define(
            "mu_p4",
            "ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiM4D<double>>(35.0, -1.4, 0.2, 0.10566)",
        )
        df = df.Define(
            "sf_nom",
            f'{trg.provider.ref}->getSF_singleIsoMu_key(mu_p4, "{key}", ::correction::UncScale::Central, false)',
        )
        df = df.Define(
            "sf_up",
            f'{trg.provider.ref}->getSF_singleIsoMu_key(mu_p4, "{key}", ::correction::UncScale::Up, false)',
        )
        df = df.Define(
            "sf_dn",
            f'{trg.provider.ref}->getSF_singleIsoMu_key(mu_p4, "{key}", ::correction::UncScale::Down, false)',
        )
        self.assertAlmostEqual(
            float(df.Take["float"]("sf_nom").GetValue()[0]), nom, places=6
        )
        self.assertAlmostEqual(
            float(df.Take["float"]("sf_up").GetValue()[0]), nom + syst, places=6
        )
        self.assertAlmostEqual(
            float(df.Take["float"]("sf_dn").GetValue()[0]), nom - syst, places=6
        )

        # Verify defineUnshiftedVariations propagates Muon_p4_preFSR & Muon_pfRelIso04_all_fsrCorr
        from Corrections.CorrectionsCore import defineUnshiftedVariations

        df_aux = ROOT.RDataFrame(1)
        df_aux = df_aux.Define("Muon_p4_Central", "RVecLV{}")
        df_aux = df_aux.Define("Muon_p4_preFSR_Central", "RVecLV{}")
        df_aux = df_aux.Define("Muon_pfRelIso04_all_fsrCorr_Central", "RVecF{}")
        df_aux = df_aux.Define("Jet_p4_Central", "RVecLV{}")
        df_aux = df_aux.Define("Jet_p4_JES_TotalUp", "RVecLV{}")
        df_aux = df_aux.Define("Jet_p4_JES_TotalDown", "RVecLV{}")
        df_aux, _ = defineUnshiftedVariations(
            df_aux, {"Central": [], "JES_Total": ["Jet"]}, ["Muon", "Jet"]
        )
        cols = {str(c) for c in df_aux.GetColumnNames()}
        for s in ("JES_TotalUp", "JES_TotalDown"):
            self.assertIn(f"Muon_p4_preFSR_{s}", cols)
            self.assertIn(f"Muon_pfRelIso04_all_fsrCorr_{s}", cols)


if __name__ == "__main__":
    unittest.main()
