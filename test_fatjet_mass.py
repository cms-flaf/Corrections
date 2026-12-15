"""AK8 jet mass scale (JMS) and resolution (JMR) variations of FatJetMassProducer (fatjet_mass.h).

JMS scales the mass only. JMR is the hybrid method around the regression target: a jet within
3 sigma of its reference (gen top > gen H/W/Z > gen soft-drop mass) is scaled, so
m(up) + m(down) = 2 m; any other jet is smeared up and kept nominal down. Needs the analysis
environment (ROOT, correctionlib, FLAF_PATH).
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

from Corrections.fatjet_mass import FatJetMassProducer

sys.path = _sys_path

NS = "::correction::fatjet_mass"
CONFIG = {
    "resolution": {
        "pt_edges": [200, 300, 400, 600],
        "resonant": [0.15, 0.11, 0.10, 0.075],
        "genjet": [0.14, 0.13, 0.11, 0.09],
        "min_ref_mass": 10,
    }
}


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


def _vec(values):
    return "std::vector<double>{" + ", ".join(repr(float(v)) for v in values) + "}"


def _rvf(xs):
    return "RVecF{" + ", ".join(f"{float(x)}f" for x in xs) + "}"


def _rvi(xs, type_="int"):
    return f"ROOT::VecOps::RVec<{type_}>{{" + ", ".join(str(int(x)) for x in xs) + "}"


class TestFatJetMass(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)
        cls.prod = FatJetMassProducer(CONFIG)

    def _masses(self, jet, gen_parts=(), gen_jet=None, sub_jets=(), event=12345):
        """Central, JMS up/down and JMR up/down regressed masses and pts of one fat jet.

        jet = (pt, eta, phi, mass, massCorr); gen_parts = [(pdg, mother, eta, phi, mass)];
        gen_jet = (eta, phi) or None (no match); sub_jets = [(pt, eta, phi, mass)]."""
        p = self.prod
        pt, eta, phi, mass, corr = jet
        df = ROOT.RDataFrame(1)
        cols = {
            "p4": f"RVecLV{{LorentzVectorM({pt}, {eta}, {phi}, {mass})}}",
            "corr": _rvf([corr]),
            "gj_idx": _rvi([0 if gen_jet else -1], "short"),
            "gp_pdg": _rvi([g[0] for g in gen_parts]),
            "gp_mom": _rvi([g[1] for g in gen_parts], "short"),
            "gp_eta": _rvf([g[2] for g in gen_parts]),
            "gp_phi": _rvf([g[3] for g in gen_parts]),
            "gp_mass": _rvf([g[4] for g in gen_parts]),
            "gj_eta": _rvf([gen_jet[0]] if gen_jet else []),
            "gj_phi": _rvf([gen_jet[1]] if gen_jet else []),
            "sg_pt": _rvf([s[0] for s in sub_jets]),
            "sg_eta": _rvf([s[1] for s in sub_jets]),
            "sg_phi": _rvf([s[2] for s in sub_jets]),
            "sg_mass": _rvf([s[3] for s in sub_jets]),
        }
        for name, expr in cols.items():
            df = df.Define(name, f"using namespace ::correction; return {expr};")
        args = (
            f"{p.jmr!r}, {_vec(p.pt_edges)}, {_vec(p.sigma_resonant)},"
            f" {_vec(p.sigma_genjet)}, {p.min_ref_mass!r}, gj_idx, gp_pdg, gp_mom, gp_eta,"
            " gp_phi, gp_mass, gj_eta, gj_phi, sg_pt, sg_eta, sg_phi, sg_mass, 1u, 1u,"
            f" {event}ull"
        )
        exprs = {
            "central": "p4",
            "jms_up": f"{NS}::scaleMass(p4, {1 + p.jms!r})",
            "jms_down": f"{NS}::scaleMass(p4, {1 - p.jms!r})",
            "jmr_up": f"{NS}::smearMassHybrid(p4, corr, +1, {args})",
            "jmr_down": f"{NS}::smearMassHybrid(p4, corr, -1, {args})",
        }
        out = {}
        for name, expr in exprs.items():
            df = df.Define(f"{name}_m", f"double({expr}.at(0).mass()) * corr.at(0)")
            df = df.Define(f"{name}_pt", f"double({expr}.at(0).pt())")
            out[name] = (
                df.Take["double"](f"{name}_m"),
                df.Take["double"](f"{name}_pt"),
            )
        return {k: (m.GetValue()[0], q.GetValue()[0]) for k, (m, q) in out.items()}

    # gen H -> b b inside the jet
    HIGGS = [
        (25, -1, 0.0, 0.0, 125.0),
        (5, 0, 0.2, 0.1, 4.8),
        (-5, 0, -0.2, -0.1, 4.8),
    ]

    def _assert_scaled(self, r, m_ref):
        m = r["central"][0]
        self.assertAlmostEqual(r["jmr_up"][0] + r["jmr_down"][0], 2 * m, places=4)
        # up moves away from the reference, down towards it
        self.assertGreater(abs(r["jmr_up"][0] - m_ref), abs(m - m_ref))
        self.assertLess(abs(r["jmr_down"][0] - m_ref), abs(m - m_ref))

    def test_jms_scales_the_mass_only(self):
        r = self._masses((450.0, 0.3, 1.0, 110.0, 1.1))
        m, pt = r["central"]
        self.assertAlmostEqual(r["jms_up"][0], 1.02 * m, places=4)
        self.assertAlmostEqual(r["jms_down"][0], 0.98 * m, places=4)
        for k in ("jms_up", "jms_down", "jmr_up", "jmr_down"):
            self.assertAlmostEqual(r[k][1], pt, places=4)

    def test_resonant_jet_is_scaled_around_the_gen_mass(self):
        # regressed mass 120 x 1.1 = 132 GeV, reference 125 GeV
        r = self._masses((450.0, 0.0, 0.0, 120.0, 1.1), gen_parts=self.HIGGS)
        self._assert_scaled(r, 125.0)
        # sf_up = sqrt(1 + (0.03 / 0.10)^2) in 400-600 GeV
        sf_up = (1 + (0.03 / 0.10) ** 2) ** 0.5
        self.assertAlmostEqual(
            r["jmr_up"][0], 125.0 + sf_up * (r["central"][0] - 125.0), places=3
        )

    def test_top_has_priority_over_its_w(self):
        top = [
            (6, -1, 0.0, 0.0, 172.5),
            (24, 0, 0.1, 0.0, 80.4),
            (5, 0, -0.3, 0.1, 4.8),
            (1, 1, 0.2, 0.2, 0.0),
            (-2, 1, 0.3, -0.2, 0.0),
        ]
        r = self._masses((650.0, 0.0, 0.0, 160.0, 1.0), gen_parts=top)
        self._assert_scaled(r, 172.5)

    def test_daughter_outside_the_jet_falls_back_to_the_gen_jet(self):
        higgs_out = [self.HIGGS[0], self.HIGGS[1], (-5, 0, 0.9, 0.0, 4.8)]
        sub = [(250.0, 0.05, 0.0, 15.0), (150.0, -0.2, 0.1, 10.0)]
        r = self._masses(
            (450.0, 0.0, 0.0, 70.0, 1.0),
            gen_parts=higgs_out,
            gen_jet=(0.0, 0.0),
            sub_jets=sub,
        )
        m_sd = (
            ROOT.Math.PtEtaPhiMVector(*sub[0]) + ROOT.Math.PtEtaPhiMVector(*sub[1])
        ).M()
        self._assert_scaled(r, m_sd)

    def test_unmatched_jet_is_smeared_up_only(self):
        r = self._masses((450.0, 0.0, 0.0, 120.0, 1.1))
        self.assertEqual(r["jmr_down"][0], r["central"][0])
        self.assertNotAlmostEqual(r["jmr_up"][0], r["central"][0], places=4)

    def test_jet_beyond_three_sigma_is_not_scaled(self):
        # regressed mass 300 GeV vs gen H 125 GeV, far outside 3 x 10%
        r = self._masses((450.0, 0.0, 0.0, 300.0, 1.0), gen_parts=self.HIGGS)
        self.assertEqual(r["jmr_down"][0], r["central"][0])

    def test_smearing_is_fixed_by_the_event(self):
        a = self._masses((450.0, 0.0, 0.0, 120.0, 1.1), event=777)
        b = self._masses((450.0, 0.0, 0.0, 120.0, 1.1), event=777)
        c = self._masses((450.0, 0.0, 0.0, 120.0, 1.1), event=778)
        self.assertEqual(a["jmr_up"][0], b["jmr_up"][0])
        self.assertNotEqual(a["jmr_up"][0], c["jmr_up"][0])

    def test_off_shell_resonance_falls_back_to_the_gen_jet(self):
        # W* -> q q' of 5 GeV inside the jet: below min_ref_mass, so the gen jet is used
        w_star = [
            (24, -1, 0.0, 0.0, 5.0),
            (1, 0, 0.1, 0.0, 0.0),
            (-2, 0, -0.1, 0.0, 0.0),
        ]
        sub = [(250.0, 0.05, 0.0, 15.0), (150.0, -0.2, 0.1, 10.0)]
        r = self._masses(
            (450.0, 0.0, 0.0, 70.0, 1.0),
            gen_parts=w_star,
            gen_jet=(0.0, 0.0),
            sub_jets=sub,
        )
        m_sd = (
            ROOT.Math.PtEtaPhiMVector(*sub[0]) + ROOT.Math.PtEtaPhiMVector(*sub[1])
        ).M()
        self._assert_scaled(r, m_sd)

    def test_subjets_of_a_neighbouring_gen_jet_are_not_summed(self):
        # gen jet 0 at phi 0 (the match), gen jet 1 at phi 1.0; the third subjet, at phi 0.7,
        # is within 0.8 of gen jet 0 but closer to gen jet 1, so it is not part of the reference
        own = [(250.0, 0.05, 0.0, 15.0), (150.0, -0.2, 0.1, 10.0)]
        neighbour = (200.0, 0.0, 0.7, 20.0)
        refs = self._reference(
            (450.0, 0.0, 0.0, 70.0),
            gen_jets=[(0.0, 0.0), (0.0, 1.0)],
            sub_jets=own + [neighbour],
        )
        m_own = (
            ROOT.Math.PtEtaPhiMVector(*own[0]) + ROOT.Math.PtEtaPhiMVector(*own[1])
        ).M()
        self.assertAlmostEqual(refs[0], m_own, places=3)

    def test_at_most_two_subjets_are_summed(self):
        # three subjets closest to the one gen jet: the two closest form the reference
        subs = [
            (250.0, 0.05, 0.0, 15.0),
            (150.0, -0.2, 0.1, 10.0),
            (30.0, 0.6, 0.3, 5.0),
        ]
        refs = self._reference(
            (450.0, 0.0, 0.0, 70.0), gen_jets=[(0.0, 0.0)], sub_jets=subs
        )
        m_two = (
            ROOT.Math.PtEtaPhiMVector(*subs[0]) + ROOT.Math.PtEtaPhiMVector(*subs[1])
        ).M()
        self.assertAlmostEqual(refs[0], m_two, places=3)

    def _reference(self, jet, gen_jets, sub_jets):
        """Gen soft-drop reference mass of one fat jet matched to gen jet 0."""
        pt, eta, phi, mass = jet
        expr = (
            f"auto r = {NS}::referenceMasses("
            f"RVecLV{{LorentzVectorM({pt}, {eta}, {phi}, {mass})}}, {_rvi([0], 'short')},"
            f" {_rvi([])}, {_rvi([], 'short')}, {_rvf([])}, {_rvf([])}, {_rvf([])},"
            f" {_rvf([g[0] for g in gen_jets])}, {_rvf([g[1] for g in gen_jets])},"
            f" {_rvf([x[0] for x in sub_jets])}, {_rvf([x[1] for x in sub_jets])},"
            f" {_rvf([x[2] for x in sub_jets])}, {_rvf([x[3] for x in sub_jets])}, 10.);"
            " ROOT::VecOps::RVec<double> o; for (auto& x : r) o.push_back(x.mass); return o;"
        )
        df = ROOT.RDataFrame(1).Define("refs", f"using namespace ::correction; {expr}")
        return list(df.Take["ROOT::VecOps::RVec<double>"]("refs").GetValue()[0])

    def test_invalid_configuration_is_refused(self):
        res = CONFIG["resolution"]
        bad = [
            {
                "resolution": {
                    "pt_edges": [200, 300],
                    "resonant": [0.1],
                    "genjet": [0.1, 0.1],
                }
            },
            {"resolution": {"pt_edges": [], "resonant": [], "genjet": []}},
            {"resolution": {**res, "pt_edges": [600, 200, 300, 400]}},
            {"resolution": {**res, "resonant": [0.15, float("nan"), 0.1, 0.075]}},
            {"resolution": {**res, "genjet": [0.14, 0.13, 0.11, 0.0]}},
            {"resolution": {**res, "min_ref_mass": float("inf")}},
            {"jms": 1.5},
            {"jms": float("nan")},
            {"jmr": float("inf")},
            {"jms_source": "JMX", "jmr_source": "JMX"},
        ]
        for cfg in bad:
            with self.subTest(cfg=cfg):
                with self.assertRaises(RuntimeError):
                    FatJetMassProducer(cfg)


MET_TYPE = "PuppiMET"
GLOBAL_PARAMS = {
    "era": "Run3_2022",
    "met_type": MET_TYPE,
    "nanoAODVersions": {"data": "22Sep23", "mc": "v12"},
    "corrections": {"fatjet_mass": {"stage": "AnaTuple", **CONFIG}},
}


def _make_corrections(isData, stage="AnaTuple", global_params=GLOBAL_PARAMS):
    import copy
    import types

    from Corrections.Corrections import Corrections

    setup = types.SimpleNamespace(
        global_params=copy.deepcopy(global_params), law_run_version="test"
    )
    return Corrections(
        setup=setup,
        stage=stage,
        dataset_name="TTto2L2Nu",
        dataset_cfg={},
        process_name="TT",
        process_cfg={},
        processors={},
        isData=isData,
        trigger_class=None,
    )


class TestFatJetMassWiring(unittest.TestCase):
    """Corrections.applyScaleUncertainties with fatjet_mass configured."""

    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)

    def _frame(self, n=10):
        # one fat jet with a gen H -> b b inside, mass varied with the event number
        cols = {
            "run": "1u",
            "luminosityBlock": "1u",
            "event": "ULong64_t(rdfentry_ + 1)",
            "FatJet_p4_nano": "RVecLV{LorentzVectorM(450., 0., 0., 105. + 2. * rdfentry_)}",
            "FatJet_particleNet_massCorr": "RVecF{1.1f}",
            "FatJet_genJetAK8Idx": "ROOT::VecOps::RVec<short>{-1}",
            "GenPart_pdgId": "ROOT::VecOps::RVec<int>{25, 5, -5}",
            "GenPart_genPartIdxMother": "ROOT::VecOps::RVec<short>{-1, 0, 0}",
            "GenPart_eta": "RVecF{0.f, 0.2f, -0.2f}",
            "GenPart_phi": "RVecF{0.f, 0.1f, -0.1f}",
            "GenPart_mass": "RVecF{125.f, 4.8f, 4.8f}",
            "GenJetAK8_eta": "RVecF{}",
            "GenJetAK8_phi": "RVecF{}",
            "SubGenJetAK8_pt": "RVecF{}",
            "SubGenJetAK8_eta": "RVecF{}",
            "SubGenJetAK8_phi": "RVecF{}",
            "SubGenJetAK8_mass": "RVecF{}",
            f"{MET_TYPE}_p4_nano": "LorentzVectorM(50., 0., 0.3, 0.)",
        }
        df = ROOT.RDataFrame(n)
        for name, expr in cols.items():
            df = df.Define(name, f"using namespace ::correction; return {expr};")
        return df

    @staticmethod
    def _col(df, expr):
        return list(df.Define("_x", expr).Take["double"]("_x").GetValue())

    def test_mc_gets_the_four_trees(self):
        corr = _make_corrections(False)
        df, syst_dict = corr.applyScaleUncertainties(
            self._frame(), ["FatJet", MET_TYPE]
        )
        self.assertEqual(
            syst_dict,
            {
                "Central": ("Central", "Central"),
                "JMSUp": ("JMS", "Up"),
                "JMSDown": ("JMS", "Down"),
                "JMRUp": ("JMR", "Up"),
                "JMRDown": ("JMR", "Down"),
            },
        )
        m = self._col(df, "FatJet_p4_nano.at(0).mass()")
        for syst, f in [("JMSUp", 1.02), ("JMSDown", 0.98)]:
            for a, b in zip(self._col(df, f"FatJet_p4_{syst}.at(0).mass()"), m):
                self.assertAlmostEqual(a, f * b, places=6)
        up = self._col(df, "FatJet_p4_JMRUp.at(0).mass()")
        down = self._col(df, "FatJet_p4_JMRDown.at(0).mass()")
        for u, d, c in zip(up, down, m):
            self.assertAlmostEqual(u + d, 2 * c, places=6)
            self.assertNotAlmostEqual(u, d, places=6)
        for syst in syst_dict:
            pt = self._col(df, f"FatJet_p4_{syst}.at(0).pt()")
            self.assertTrue(all(abs(x - 450.0) < 1e-9 for x in pt))
            met = self._col(df, f"{MET_TYPE}_p4_{syst}.pt()")
            self.assertTrue(all(abs(x - 50.0) < 1e-9 for x in met))

    def test_data_gets_central_only(self):
        df = ROOT.RDataFrame(1).Define(
            "FatJet_p4_nano",
            "using namespace ::correction; return RVecLV{LorentzVectorM(450., 0., 0., 100.)};",
        )
        df, syst_dict = _make_corrections(True).applyScaleUncertainties(df, ["FatJet"])
        self.assertEqual(syst_dict, {"Central": ("Central", "Central")})

    def test_other_stage_is_refused(self):
        # Allowed where applyScaleUncertainties runs: AnaTuple, AnalysisCache, HistTuple.
        params = dict(GLOBAL_PARAMS)
        params["corrections"] = {
            "fatjet_mass": {"stages": ["AnaTuple", "AnaTupleMerge"], **CONFIG}
        }
        with self.assertRaisesRegex(RuntimeError, "fatjet_mass"):
            _make_corrections(False, stage="AnaTupleMerge", global_params=params)
        _make_corrections(False, stage="AnaTuple", global_params=params)


if __name__ == "__main__":
    unittest.main()
