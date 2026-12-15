"""Soft-drop subjets and soft-drop mass of the AK8 jets (JetCorrectionProvider::getShiftedSubJets, jet.py).

NanoAOD FatJet_msoftdrop is the mass of the sum of the soft-drop subjets, as corrected at the MiniAOD step.
The provider re-corrects every subjet with the current AK4PFPuppi JEC, shifts it with the JER factor of its
AK8 jet and the AK4 JES sources, and rebuilds the soft-drop mass from the subjets in every variation.
jet.py stores it as FatJet_softDropMass_<syst>; FatJet_msoftdrop stays the NanoAOD value.

Checked here:
- the subjet JEC against python correctionlib, for MC and data of every campaign, with the flags jet.py uses;
- the 2024 data residual taken at pt = 30 GeV for 2 < |eta| < 2.5, as for the AK4 jets;
- JER (factor of the AK8 jet, nearest in dR for a shared subjet), JES (AK4 uncertainty at the subjet), and
  apply_jer = false;
- one, no, zero-pt and impossible subjet indices;
- the column wiring: getP4Variations, defineUnshiftedVariations and FLAF's CreateRecoP4/SelectRecoP4, per tree;
- a missing subjet input raises.

Needs the analysis environment (ROOT, correctionlib, FLAF_PATH, ANALYSIS_PATH) and /cvmfs.
"""

import math
import os
import subprocess
import sys
import unittest

# Import the package from the directory above, as the analyses do (see test_jer_gen_match.py).
repo = os.path.dirname(os.path.abspath(__file__))
_sys_path = list(sys.path)
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, os.path.dirname(repo))

import correctionlib
import ROOT

from Corrections.CorrectionsCore import central, defineUnshiftedVariations
from Corrections.jet import JetCorrProducer

sys.path = _sys_path

UNC = "::correction::JetCorrectionProvider::UncSource::"
SCALE = "::correction::UncScale::"
VARIATIONS = [
    ("Central", "Central"),
    ("Total", "Up"),
    ("Total", "Down"),
    ("JER", "Up"),
    ("JER", "Down"),
]
# Data samples whose names jet.py turns into the JEC tag of a run of each campaign.
CAMPAIGNS = {
    "2022_Summer22": "Muon_Run2022C",
    "2022_Summer22EE": "Muon_Run2022E",
    "2023_Summer23": "Muon0_Run2023C_v4",
    "2023_Summer23BPix": "Muon0_Run2023D",
    "2024_Summer24": "Muon0_Run2024C",
    "2025_Summer24": "Muon0_Run2025C",
    "2026_Summer24": "Muon0_Run2026B",
}
ALGO = "AK4PFPuppi"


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


def _rvec(values, kind="RVecF"):
    if kind == "RVecF":
        return "RVecF{" + ", ".join(f"{float(v)!r}f" for v in values) + "}"
    return f"ROOT::VecOps::RVec<{kind}>{{" + ", ".join(str(v) for v in values) + "}"


def _inputs(corr, values):
    """The inputs of a correctionlib correction, each with its declared type."""
    return [
        int(values[v.name]) if v.type == "int" else float(values[v.name])
        for v in corr.inputs
    ]


def _reference_jec(producer, pt_raw, eta, phi, run):
    """Subjet JEC of the producer's campaign from python correctionlib (L2Relative x L3Absolute x residual)."""
    cset = correctionlib.CorrectionSet.from_file(producer.jet_jsonFile)
    levels = ["L2Relative", "L3Absolute"] + (
        ["L2L3Residual"] if producer.isData else []
    )
    clamp = producer.campaign.startswith("2024") and 2.0 < abs(eta) < 2.5
    pt = pt_raw
    for level in levels:
        corr = cset[f"{producer.other_jec_tag}_{level}_{ALGO}"]
        pt_input = 30.0 if (level == "L2L3Residual" and clamp and pt < 30.0) else pt
        values = {"JetPt": pt_input, "JetEta": eta, "JetPhi": phi, "run": run}
        pt *= corr.evaluate(*_inputs(corr, values))
    return pt / pt_raw


def _valid_run(producer):
    """A run that the data residual of the producer covers (any run for MC)."""
    if not producer.isData:
        return 1
    cset = correctionlib.CorrectionSet.from_file(producer.jet_jsonFile)
    corr = cset[f"{producer.other_jec_tag}_L2L3Residual_{ALGO}"]
    if "run" not in [v.name for v in corr.inputs]:
        return 1
    for run in range(355000, 420000, 100):
        values = {"JetPt": 50.0, "JetEta": 0.5, "JetPhi": 0.1, "run": run}
        try:
            corr.evaluate(*_inputs(corr, values))
            return run
        except Exception:
            continue
    raise RuntimeError(f"no run found for {producer.other_jec_tag}")


# One toy event: three AK8 jets with two subjets (0, 1), one subjet (2) and none; subjet 3 belongs to no AK8
# jet. A gen AK8 jet matches the first AK8 jet, so it is smeared by scaling.
TOY = {
    "fj_pt": [400, 300, 260],
    "fj_eta": [0.3, -1.0, 1.5],
    "fj_phi": [0.5, 2.0, -2.0],
    "fj_mass": [120, 60, 30],
    "fj_rawFactor": [0.05, 0.04, 0.03],
    "fj_area": [2, 2, 2],
    "fj_msd": [100, 50, -1],
    "idx1": [0, 2, -1],
    "idx2": [1, -1, -1],
    "s_pt": [250, 140, 280, 30],
    "s_eta": [0.2, 0.45, -1.0, 2.0],
    "s_phi": [0.4, 0.7, 2.0, 1.0],
    "s_mass": [20, 12, 9, 3],
    "s_rawFactor": [0.1, 0.12, 0.08, 0.2],
    "gen_pt": [390],
    "gen_eta": [0.3],
    "gen_phi": [0.5],
    "gen_idx": [0, -1, -1],
}


def _evaluate(producer, toy, apply_jer=True, run=None):
    """getShiftedSubJets and getShiftedP4_FatJet on one toy event: {(source, scale): values}."""
    run = _valid_run(producer) if run is None else run
    require_run_number, want_phi = producer.jecFlags()
    df = ROOT.RDataFrame(1)
    for name, values in toy.items():
        kind = (
            "short"
            if name.startswith("idx")
            else ("int" if name == "gen_idx" else "RVecF")
        )
        df = df.Define(f"t_{name}", _rvec(values, kind))
    gen = ", t_gen_pt, t_gen_eta, t_gen_phi, t_gen_idx" if not producer.isData else ""
    flags = f"20.f, 12345, {'true' if apply_jer else 'false'}, true, {require_run_number}, {run}u, {want_phi}, false{gen}"
    fat = "t_fj_pt, t_fj_eta, t_fj_phi, t_fj_mass, t_fj_rawFactor, t_fj_area"
    df = df.Define(
        "s",
        f"{producer.provider.ref}->getShiftedSubJets({fat}, t_fj_msd, t_idx1, t_idx2,"
        f" t_s_pt, t_s_eta, t_s_phi, t_s_mass, t_s_rawFactor, {flags})",
    )
    df = df.Define("f", f"{producer.provider.ref}->getShiftedP4_FatJet({fat}, {flags})")
    variations = [(c, c) for c in ["Central"]] if producer.isData else VARIATIONS
    results = {}
    for source, scale in variations:
        key = f"{{{UNC}{source}, {SCALE}{scale}}}"
        tag = f"{source}_{scale}"
        for what, expr in [
            ("msd", f"s.softdrop_mass.at({key})"),
            ("spt", f"ROOT::RVecF(v_ops::pt(s.subjet_p4.at({key})))"),
            ("smass", f"ROOT::RVecF(v_ops::mass(s.subjet_p4.at({key})))"),
            ("fpt", f"ROOT::RVecF(v_ops::pt(f.at({key})))"),
        ]:
            df = df.Define(f"{what}_{tag}", expr)
            results[(source, scale, what)] = df.Take["ROOT::RVecF"](f"{what}_{tag}")
    return {k: [float(x) for x in v.GetValue()[0]] for k, v in results.items()}, run


def _pair_mass(pts, etas, phis, masses, i, j):
    total = ROOT.Math.PtEtaPhiMVector(0, 0, 0, 0)
    for k in (i, j):
        total += ROOT.Math.PtEtaPhiMVector(pts[k], etas[k], phis[k], masses[k])
    return total.M()


class TestSoftDropMassMC(unittest.TestCase):
    """2022_Summer22 MC, JES Total and JER."""

    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)
        cls.mc = JetCorrProducer("2022_Summer22", isData=False, sample_name="TTto2L2Nu")
        cls.v, cls.run_number = _evaluate(cls.mc, TOY)

    def test_mass_is_the_mass_of_the_subjets(self):
        for source, scale in VARIATIONS:
            msd = self.v[(source, scale, "msd")]
            spt = self.v[(source, scale, "spt")]
            smass = self.v[(source, scale, "smass")]
            two = _pair_mass(spt, TOY["s_eta"], TOY["s_phi"], smass, 0, 1)
            self.assertAlmostEqual(msd[0], two, delta=1e-4 * two)
            self.assertAlmostEqual(msd[1], smass[2], places=4)
            self.assertEqual(msd[2], -1.0)

    def test_jec_matches_correctionlib(self):
        # Without JER, the Central subjets carry only the JEC.
        values, run = _evaluate(self.mc, TOY, apply_jer=False)
        for k in range(len(TOY["s_pt"])):
            raw = 1 - TOY["s_rawFactor"][k]
            jec = _reference_jec(
                self.mc, TOY["s_pt"][k] * raw, TOY["s_eta"][k], TOY["s_phi"][k], run
            )
            self.assertNotAlmostEqual(jec, 1 / raw, places=3)
            self.assertAlmostEqual(
                values[("Central", "Central", "spt")][k] / (TOY["s_pt"][k] * raw * jec),
                1,
                places=5,
            )
            self.assertAlmostEqual(
                values[("Central", "Central", "smass")][k]
                / (TOY["s_mass"][k] * raw * jec),
                1,
                places=5,
            )

    def test_jer_moves_each_subjet_with_its_ak8_jet(self):
        v = self.v
        for scale in ["Up", "Down"]:
            fat = v[("JER", scale, "fpt")]
            fat_c = v[("Central", "Central", "fpt")]
            sub = v[("JER", scale, "spt")]
            sub_c = v[("Central", "Central", "spt")]
            for k, parent in [(0, 0), (1, 0), (2, 1)]:
                self.assertAlmostEqual(
                    sub[k] / sub_c[k], fat[parent] / fat_c[parent], places=5
                )
            # A subjet without an AK8 jet is not smeared.
            self.assertAlmostEqual(sub[3], sub_c[3], places=4)
        self.assertNotAlmostEqual(
            v[("JER", "Up", "fpt")][0], v[("JER", "Down", "fpt")][0], places=2
        )

    def test_jes_uses_the_ak4_uncertainty_at_the_subjet(self):
        cset = correctionlib.CorrectionSet.from_file(self.mc.jet_jsonFile)
        tag = JetCorrProducer.jec_tag_map_mc["2022_Summer22"][0]
        unc = cset[f"{tag}_Total_{ALGO}"]
        v = self.v
        for k in range(len(TOY["s_pt"])):
            pt_c = v[("Central", "Central", "spt")][k]
            u = unc.evaluate(TOY["s_eta"][k], pt_c)
            self.assertAlmostEqual(v[("Total", "Up", "spt")][k] / pt_c, 1 + u, places=5)
            self.assertAlmostEqual(
                v[("Total", "Down", "spt")][k] / pt_c, 1 - u, places=5
            )
        msd = {s: v[("Total", s, "msd")][0] for s in ["Up", "Down"]}
        self.assertGreater(msd["Up"], v[("Central", "Central", "msd")][0])
        self.assertLess(msd["Down"], v[("Central", "Central", "msd")][0])

    def test_without_jer_the_jer_variations_equal_central(self):
        values, _ = _evaluate(self.mc, TOY, apply_jer=False)
        for scale in ["Up", "Down"]:
            self.assertEqual(
                values[("JER", scale, "spt")], values[("Central", "Central", "spt")]
            )

    def test_shared_subjet_takes_the_nearest_ak8_jet(self):
        # Both AK8 jets list subjets 0 and 1; subjet 1 is nearer the second one.
        toy = dict(TOY)
        toy.update(
            fj_pt=[400, 300],
            fj_eta=[0.2, 0.46],
            fj_phi=[0.4, 0.71],
            fj_mass=[120, 60],
            fj_rawFactor=[0.05, 0.04],
            fj_area=[2, 2],
            fj_msd=[100, 50],
            idx1=[0, 0],
            idx2=[1, 1],
            gen_idx=[0, -1],
        )
        v, _ = _evaluate(self.mc, toy)
        fat = [
            v[("JER", "Up", "fpt")][i] / v[("Central", "Central", "fpt")][i]
            for i in range(2)
        ]
        sub = [
            v[("JER", "Up", "spt")][k] / v[("Central", "Central", "spt")][k]
            for k in range(2)
        ]
        self.assertNotAlmostEqual(fat[0], fat[1], places=4)
        self.assertAlmostEqual(sub[0], fat[0], places=5)
        self.assertAlmostEqual(sub[1], fat[1], places=5)

    def test_zero_pt_subjet_is_left_out(self):
        toy = dict(TOY)
        toy["s_pt"] = [250, 0, 280, 30]  # subjet 1 has pt = 0 but a mass
        v, _ = _evaluate(self.mc, toy)
        for source, scale in VARIATIONS:
            msd = v[(source, scale, "msd")][0]
            self.assertTrue(math.isfinite(msd))
            self.assertAlmostEqual(msd, v[(source, scale, "smass")][0], places=3)

    def test_impossible_indices_throw(self):
        for idx1, idx2 in [(5, -1), (-1, 0), (0, 7), (-2, -1)]:
            toy = dict(TOY)
            toy.update(idx1=[idx1, 2, -1], idx2=[idx2, -1, -1])
            with self.assertRaises(Exception) as ctx:
                _evaluate(self.mc, toy)
            self.assertIn("invalid subjet indices", str(ctx.exception))


class TestSubJetJECCampaigns(unittest.TestCase):
    """The subjet JEC of MC and data of every campaign, with the flags jet.py uses."""

    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)

    def _check(self, producer, toy):
        values, run = _evaluate(producer, toy, apply_jer=False)
        for k in range(len(toy["s_pt"])):
            raw = 1 - toy["s_rawFactor"][k]
            jec = _reference_jec(
                producer, toy["s_pt"][k] * raw, toy["s_eta"][k], toy["s_phi"][k], run
            )
            self.assertAlmostEqual(
                values[("Central", "Central", "spt")][k] / (toy["s_pt"][k] * raw * jec),
                1,
                places=5,
                msg=f"{producer.campaign} data={producer.isData} subjet {k}",
            )
        msd = values[("Central", "Central", "msd")]
        spt = values[("Central", "Central", "spt")]
        smass = values[("Central", "Central", "smass")]
        two = _pair_mass(spt, toy["s_eta"], toy["s_phi"], smass, 0, 1)
        self.assertAlmostEqual(msd[0], two, delta=1e-4 * two)

    def test_mc_and_data_of_every_campaign(self):
        # Subjet 3 is a low-pt subjet at |eta| = 2.4, where the 2024 data residual is taken at 30 GeV.
        toy = dict(TOY)
        toy.update(s_pt=[250, 140, 280, 12], s_eta=[0.2, 0.45, -1.0, 2.4])
        for campaign, data_sample in CAMPAIGNS.items():
            for is_data, sample in [(False, "TTto2L2Nu"), (True, data_sample)]:
                with self.subTest(campaign=campaign, data=is_data):
                    producer = JetCorrProducer(
                        campaign, isData=is_data, sample_name=sample
                    )
                    self._check(producer, toy)

    def test_data_has_only_central(self):
        producer = JetCorrProducer(
            "2023_Summer23", isData=True, sample_name=CAMPAIGNS["2023_Summer23"]
        )
        run = _valid_run(producer)
        require_run_number, want_phi = producer.jecFlags()
        df = ROOT.RDataFrame(1)
        for name, values in TOY.items():
            kind = (
                "short"
                if name.startswith("idx")
                else ("int" if name == "gen_idx" else "RVecF")
            )
            df = df.Define(f"t_{name}", _rvec(values, kind))
        df = df.Define(
            "n",
            f"(int){producer.provider.ref}->getShiftedSubJets(t_fj_pt, t_fj_eta, t_fj_phi, t_fj_mass,"
            " t_fj_rawFactor, t_fj_area, t_fj_msd, t_idx1, t_idx2, t_s_pt, t_s_eta, t_s_phi, t_s_mass,"
            f" t_s_rawFactor, 20.f, 12345, false, true, {require_run_number}, {run}u, {want_phi}, false)"
            ".softdrop_mass.size()",
        )
        self.assertEqual(df.Take["int"]("n").GetValue()[0], 1)


class TestColumnWiring(unittest.TestCase):
    """getP4Variations + defineUnshiftedVariations + FLAF CreateRecoP4/SelectRecoP4, tree by tree."""

    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)
        import FLAF.Common.BaselineSelection as Baseline

        cls.Baseline = Baseline
        cls.mc = JetCorrProducer("2023_Summer23", isData=False, sample_name="TTto2L2Nu")

    def _toy_df(self, drop=()):
        cols = {
            "Jet_pt": "RVecF{80.f}",
            "Jet_eta": "RVecF{0.5f}",
            "Jet_phi": "RVecF{1.f}",
            "Jet_mass": "RVecF{10.f}",
            "Jet_rawFactor": "RVecF{0.05f}",
            "Jet_area": "RVecF{0.5f}",
            "Jet_genJetIdx": "ROOT::VecOps::RVec<short>{-1}",
            "GenJet_pt": "RVecF{}",
            "GenJet_eta": "RVecF{}",
            "GenJet_phi": "RVecF{}",
            "FatJet_pt": _rvec(TOY["fj_pt"]),
            "FatJet_eta": _rvec(TOY["fj_eta"]),
            "FatJet_phi": _rvec(TOY["fj_phi"]),
            "FatJet_mass": _rvec(TOY["fj_mass"]),
            "FatJet_rawFactor": _rvec(TOY["fj_rawFactor"]),
            "FatJet_area": _rvec(TOY["fj_area"]),
            "FatJet_msoftdrop": _rvec(TOY["fj_msd"]),
            "FatJet_subJetIdx1": _rvec(TOY["idx1"], "short"),
            "FatJet_subJetIdx2": _rvec(TOY["idx2"], "short"),
            "FatJet_genJetAK8Idx": "ROOT::VecOps::RVec<short>{0, -1, -1}",
            "GenJetAK8_pt": "RVecF{390.f}",
            "GenJetAK8_eta": "RVecF{0.3f}",
            "GenJetAK8_phi": "RVecF{0.5f}",
            "SubJet_pt": _rvec(TOY["s_pt"]),
            "SubJet_eta": _rvec(TOY["s_eta"]),
            "SubJet_phi": _rvec(TOY["s_phi"]),
            "SubJet_mass": _rvec(TOY["s_mass"]),
            "SubJet_rawFactor": _rvec(TOY["s_rawFactor"]),
            "Tau_pt": "RVecF{40.f}",
            "Tau_eta": "RVecF{0.1f}",
            "Tau_phi": "RVecF{0.2f}",
            "Tau_mass": "RVecF{1.f}",
            "Rho_fixedGridRhoFastjetAll": "20.f",
            "event": "12345ULL",
            "run": "1u",
        }
        df = ROOT.RDataFrame(1)
        for name, expr in cols.items():
            if name not in drop:
                df = df.Define(name, expr)
        return df

    def _trees(self):
        objects = ["Jet", "FatJet", "SubJet", "Tau"]
        saved = self.Baseline.ana_reco_object_collections["v12"]
        self.Baseline.ana_reco_object_collections["v12"] = objects
        try:
            df = self.Baseline.CreateRecoP4(self._toy_df())
            df, source_dict = self.mc.getP4Variations(df, {central: []}, True, True)
            # A source that shifts only a non-jet object, and one that shifts only the AK8 jets (as JMS/JMR).
            for source, obj in [("ToyTau", "Tau"), ("ToyFat", "FatJet")]:
                source_dict[source] = [obj]
                for scale, factor in [("Up", 1.1), ("Down", 0.9)]:
                    df = df.Define(
                        f"{obj}_p4_{source}{scale}",
                        f"{obj}_p4_{'Central' if obj == 'FatJet' else 'nano'} * {factor}",
                    )
            df, syst_dict = defineUnshiftedVariations(df, source_dict, objects)
            trees = {}
            for syst in list(syst_dict) + ["nano"]:
                t = self.Baseline.SelectRecoP4(df, syst)
                t = t.Define("sd", "FatJet_softDropMass")
                t = t.Define("ms", "FatJet_msoftdrop")
                t = t.Define(
                    "pair",
                    "ROOT::RVecF{float((SubJet_p4[0] + SubJet_p4[1]).M()), float(SubJet_p4[2].M())}",
                )
                trees[syst] = {
                    c: t.Take["ROOT::RVecF"](c) for c in ["sd", "ms", "pair"]
                }
        finally:
            self.Baseline.ana_reco_object_collections["v12"] = saved
        values = {
            s: {c: [float(x) for x in r.GetValue()[0]] for c, r in cols.items()}
            for s, cols in trees.items()
        }
        return values, source_dict

    def test_wiring(self):
        values, source_dict = self._trees()
        jet_sources = ["Central", "JES_Total", "JER"]
        for source in jet_sources:
            self.assertIn("SubJet", source_dict[source])
        jet_trees = ["Central", "JES_TotalUp", "JES_TotalDown", "JERUp", "JERDown"]
        for syst, v in values.items():
            # FatJet_msoftdrop is the NanoAOD value in every tree.
            self.assertEqual(v["ms"], [float(x) for x in TOY["fj_msd"]], syst)
            if syst in jet_trees:
                self.assertAlmostEqual(
                    v["sd"][0], v["pair"][0], delta=1e-4 * v["pair"][0]
                )
                self.assertAlmostEqual(v["sd"][1], v["pair"][1], places=4)
                self.assertEqual(v["sd"][2], -1.0)
        central_sd = values["Central"]["sd"]
        self.assertNotEqual(central_sd, values["nano"]["sd"])
        self.assertGreater(values["JES_TotalUp"]["sd"][0], central_sd[0])
        self.assertLess(values["JES_TotalDown"]["sd"][0], central_sd[0])
        self.assertNotEqual(values["JERUp"]["sd"], central_sd)
        for syst in ["ToyTauUp", "ToyTauDown", "ToyFatUp", "ToyFatDown"]:
            self.assertEqual(values[syst]["sd"], central_sd, syst)
        self.assertEqual(values["nano"]["sd"], [float(x) for x in TOY["fj_msd"]])

    def test_missing_subjet_input_raises(self):
        df = self._toy_df(drop=("SubJet_rawFactor",))
        for obj in ["Jet", "FatJet"]:
            df = df.Define(
                f"{obj}_p4_nano",
                f"ROOT::VecOps::RVec<LorentzVectorM> v({obj}_pt.size()); for (size_t i = 0; i < v.size(); ++i)"
                f" v[i] = LorentzVectorM({obj}_pt[i], {obj}_eta[i], {obj}_phi[i], {obj}_mass[i]); return v;",
            )
        with self.assertRaises(RuntimeError) as ctx:
            self.mc.getP4Variations(df, {central: []}, True, True)
        self.assertIn("SubJet_rawFactor", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
