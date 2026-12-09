"""Soft-drop subjets and soft-drop mass of JetCorrectionProvider::getShiftedP4_FatJetWithSubJets.

NanoAOD FatJet_msoftdrop is the mass of the sum of the soft-drop subjets. In every variation the provider
rebuilds it from the subjets it corrects and shifts: a jet with two subjets takes the mass of their sum, a jet
with one subjet the mass of that subjet, a jet without a subjet keeps the NanoAOD value. Each subjet takes the
JER smearing factor of its AK8 jet, so in the JER variations the soft-drop mass moves with the AK8 pt.
The AK8 jets are shifted as by getShiftedP4_FatJet. Needs the analysis environment (ROOT, correctionlib,
FLAF_PATH, ANALYSIS_PATH) and /cvmfs.
"""

import os
import subprocess
import sys
import unittest

# Import the package from the directory above, as the analyses do (see test_jer_gen_match.py).
repo = os.path.dirname(os.path.abspath(__file__))
_sys_path = list(sys.path)
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, os.path.dirname(repo))

import ROOT

from Corrections.jet import JetCorrProducer

sys.path = _sys_path

CAMPAIGN = "2022_Summer22"
UNC = "::correction::JetCorrectionProvider::UncSource::"
SCALE = "::correction::UncScale::"
VARIATIONS = [
    ("Central", "Central"),
    ("Total", "Up"),
    ("Total", "Down"),
    ("JER", "Up"),
    ("JER", "Down"),
]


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


class TestSoftDropMass(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)
        cls.mc = JetCorrProducer(CAMPAIGN, isData=False, sample_name="TTto2L2Nu")
        cls.values = cls._evaluate(cls.mc)

    @staticmethod
    def _evaluate(producer):
        # Three AK8 jets: two subjets (0, 1), one subjet (2), none. Subjet 3 belongs to no AK8 jet.
        # A gen AK8 jet matches the first AK8 jet, so it is smeared by scaling.
        df = ROOT.RDataFrame(1)
        for name, value in [
            ("pt", "RVecF{400.f, 300.f, 260.f}"),
            ("eta", "RVecF{0.3f, -1.0f, 1.5f}"),
            ("phi", "RVecF{0.5f, 2.0f, -2.0f}"),
            ("mass", "RVecF{120.f, 60.f, 30.f}"),
            ("rawFactor", "RVecF{0.05f, 0.04f, 0.03f}"),
            ("area", "RVecF{2.f, 2.f, 2.f}"),
            ("msd", "RVecF{100.f, 50.f, -1.f}"),
            ("idx1", "ROOT::VecOps::RVec<short>{0, 2, -1}"),
            ("idx2", "ROOT::VecOps::RVec<short>{1, -1, -1}"),
            ("s_pt", "RVecF{250.f, 140.f, 280.f, 30.f}"),
            ("s_eta", "RVecF{0.2f, 0.45f, -1.0f, 2.0f}"),
            ("s_phi", "RVecF{0.4f, 0.7f, 2.0f, 1.0f}"),
            ("s_mass", "RVecF{20.f, 12.f, 9.f, 3.f}"),
            ("s_rawFactor", "RVecF{0.1f, 0.12f, 0.08f, 0.2f}"),
            ("gen_pt", "RVecF{390.f}"),
            ("gen_eta", "RVecF{0.3f}"),
            ("gen_phi", "RVecF{0.5f}"),
            ("gen_idx", "ROOT::VecOps::RVec<int>{0, -1, -1}"),
        ]:
            df = df.Define(f"j_{name}", value)
        df = df.Define(
            "r",
            f"{producer.provider.ref}->getShiftedP4_FatJetWithSubJets(j_pt, j_eta, j_phi, j_mass, j_rawFactor,"
            " j_area, j_msd, j_idx1, j_idx2, j_s_pt, j_s_eta, j_s_phi, j_s_mass, j_s_rawFactor,"
            " 20.f, 12345, true, true, false, 1u, false, false, j_gen_pt, j_gen_eta, j_gen_phi, j_gen_idx)",
        )
        results = {}
        for source, scale in VARIATIONS:
            key = f"{{{UNC}{source}, {SCALE}{scale}}}"
            for what, expr in [
                ("msd", f"r.msoftdrop.at({key})"),
                ("fat", f"ROOT::RVecF(v_ops::pt(r.fatjet_p4.at({key})))"),
                ("spt", f"ROOT::RVecF(v_ops::pt(r.subjet_p4.at({key})))"),
                (
                    "pair",
                    f"ROOT::RVecF{{float((r.subjet_p4.at({key})[0] + r.subjet_p4.at({key})[1]).M()),"
                    f" float(r.subjet_p4.at({key})[2].M())}}",
                ),
            ]:
                col = f"{what}_{source}_{scale}"
                df = df.Define(col, expr)
                results[col] = df.Take["ROOT::RVecF"](col)
        return {k: list(v.GetValue()[0]) for k, v in results.items()}

    def test_mass_is_rebuilt_from_the_subjets(self):
        v = self.values
        for source, scale in VARIATIONS:
            msd = v[f"msd_{source}_{scale}"]
            pair = v[f"pair_{source}_{scale}"]
            self.assertAlmostEqual(msd[0], pair[0], places=3)
            self.assertAlmostEqual(msd[1], pair[1], places=4)
            self.assertEqual(msd[2], -1.0)

    def test_subjets_are_recorrected(self):
        # The JEC of a subjet differs from the NanoAOD one; the rebuild is not the NanoAOD mass.
        self.assertNotAlmostEqual(
            self.values["msd_Central_Central"][0], 100.0, places=1
        )

    def test_jer_moves_mass_with_the_ak8_jet(self):
        v = self.values
        for scale in ["Up", "Down"]:
            fat = v[f"fat_JER_{scale}"][0] / v["fat_Central_Central"][0]
            msd = v[f"msd_JER_{scale}"][0] / v["msd_Central_Central"][0]
            self.assertAlmostEqual(fat, msd, places=5)
        self.assertNotAlmostEqual(v["fat_JER_Up"][0], v["fat_JER_Down"][0], places=2)
        # A subjet without an AK8 jet is not smeared.
        self.assertAlmostEqual(
            v["spt_JER_Up"][3], v["spt_Central_Central"][3], places=4
        )

    def test_jes_shifts_the_subjets(self):
        v = self.values
        up, down, nom = (
            v[f"msd_{s}"][0] for s in ["Total_Up", "Total_Down", "Central_Central"]
        )
        self.assertGreater(up, nom)
        self.assertLess(down, nom)
        for k in range(4):
            self.assertGreater(v["spt_Total_Up"][k], v["spt_Central_Central"][k])

    def test_ak8_jets_match_getShiftedP4_FatJet(self):
        df = ROOT.RDataFrame(1).Define(
            "m",
            f"{self.mc.provider.ref}->getShiftedP4_FatJet(RVecF{{400.f, 300.f, 260.f}}, RVecF{{0.3f, -1.0f, 1.5f}},"
            " RVecF{0.5f, 2.0f, -2.0f}, RVecF{120.f, 60.f, 30.f}, RVecF{0.05f, 0.04f, 0.03f}, RVecF{2.f, 2.f, 2.f},"
            " 20.f, 12345, true, true, false, 1u, false, false, RVecF{390.f}, RVecF{0.3f}, RVecF{0.5f},"
            " ROOT::VecOps::RVec<int>{0, -1, -1})",
        )
        for source, scale in VARIATIONS:
            col = f"p_{source}_{scale}"
            df = df.Define(
                col,
                f"ROOT::RVecF(v_ops::pt(m.at({{{UNC}{source}, {SCALE}{scale}}})))",
            )
            pts = list(df.Take["ROOT::RVecF"](col).GetValue()[0])
            self.assertEqual(pts, self.values[f"fat_{source}_{scale}"])


if __name__ == "__main__":
    unittest.main()
