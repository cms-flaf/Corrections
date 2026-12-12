"""MET of the shifted trees.

In the tree of a systematic source, the objects the source shifts take their shifted p4 and every
other object keeps its Central correction, so the MET of that tree is the Central MET minus the
shifts of the source's objects relative to Central. Needs the analysis environment (ROOT,
correctionlib, FLAF_PATH).
"""

import os
import subprocess
import sys
import unittest

# Import the package from the directory above, as the analyses do: run from here, the script's own
# directory would make `Corrections` resolve to Corrections.py. The path is restored afterwards so
# that test modules loaded after this one in the same run still import.
repo = os.path.dirname(os.path.abspath(__file__))
_sys_path = list(sys.path)
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, os.path.dirname(repo))

import ROOT

from Corrections.CorrectionsCore import central, getScales, getSystName, nano
from Corrections.met import METCorrProducer

sys.path = _sys_path

MET_TYPE = "PuppiMET"
LV = "ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiM4D<double>>"
N_EVENTS = 20

# object -> (base pt, number of objects); every p4 depends on the event number, so each event
# tests different values.
OBJECTS = {"Electron": (35.0, 2), "Muon": (28.0, 1), "Tau": (45.0, 2), "Jet": (60.0, 3)}
SOURCES = {
    "EleES": ["Electron"],
    "TauES_DM0": ["Tau"],
    "ScaRe": ["Muon"],
    "MuScale": ["Muon"],
    "MuRes": ["Muon"],
    "JES_Total": ["Jet", "FatJet"],
    "FatJetOnly": ["FatJet"],
}
CENTRAL_SF = {"Electron": 1.02, "Muon": 0.995, "Tau": 0.97, "Jet": 1.08}
SHIFT_SF = {"Up": 1.03, "Down": 0.98}


def _setup_root():
    for flag in subprocess.run(
        ["correction", "config", "--cflags"], capture_output=True, text=True, check=True
    ).stdout.split():
        if flag.startswith("-I"):
            ROOT.gInterpreter.AddIncludePath(flag[2:])
    # met.h relies on the FLAF types and printing helpers declared before it.
    for header in ["AnalysisTools.h", "TextIO.h"]:
        ROOT.gInterpreter.Declare(
            f'#include "{os.environ["FLAF_PATH"]}/include/{header}"'
        )


HELPERS = """
#include <ROOT/RVec.hxx>
#include <Math/Vector4D.h>
template <typename V> ROOT::VecOps::RVec<double> v_ops_px(const ROOT::VecOps::RVec<V>& v)
{ ROOT::VecOps::RVec<double> r(v.size()); for (size_t i = 0; i < v.size(); ++i) r[i] = v[i].Px(); return r; }
template <typename V> ROOT::VecOps::RVec<double> v_ops_py(const ROOT::VecOps::RVec<V>& v)
{ ROOT::VecOps::RVec<double> r(v.size()); for (size_t i = 0; i < v.size(); ++i) r[i] = v[i].Py(); return r; }
"""


def _rvec_expr(obj, factor_expr):
    base_pt, n = OBJECTS[obj]
    items = ", ".join(
        f"{LV}(({base_pt} + 3.1 * {i} + 0.7 * rdfentry_) * ({factor_expr}),"
        f" {0.3 * i - 0.4}, {1.1 * i - 2.0} + 0.05 * rdfentry_, {0.1 * i})"
        for i in range(n)
    )
    return f"ROOT::VecOps::RVec<{LV}>{{ {items} }}"


def _build_frame():
    df = ROOT.RDataFrame(N_EVENTS)
    df = df.Define(
        f"{MET_TYPE}_p4_{nano}",
        f"{LV}(50 + 2.0 * rdfentry_, 0., 0.3 * rdfentry_ - 3.0, 0.)",
    )
    source_dict = {central: list(OBJECTS) + ["FatJet"]}
    for obj in OBJECTS:
        df = df.Define(f"{obj}_p4_{nano}", _rvec_expr(obj, "1.0"))
        df = df.Define(f"{obj}_p4_{central}", _rvec_expr(obj, f"{CENTRAL_SF[obj]}"))
        df = df.Define(
            f"{obj}_p4_{central}_delta", f"{obj}_p4_{central} - {obj}_p4_{nano}"
        )
    for source, objs in SOURCES.items():
        source_dict[source] = list(objs)
        for obj in objs:
            if obj not in OBJECTS:
                continue
            for scale in getScales(source):
                syst = getSystName(source, scale)
                factor = f"{CENTRAL_SF[obj]} * {SHIFT_SF[scale]}"
                df = df.Define(f"{obj}_p4_{syst}", _rvec_expr(obj, factor))
                df = df.Define(
                    f"{obj}_p4_{syst}_delta", f"{obj}_p4_{syst} - {obj}_p4_{nano}"
                )
    return df, source_dict


class TestMetShiftPropagation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.gInterpreter.Declare(HELPERS)
        df, source_dict = _build_frame()
        cls.df, cls.source_dict = METCorrProducer().getMET(df, source_dict, MET_TYPE)
        cls.columns = {str(c) for c in cls.df.GetColumnNames()}

    def _check(self, syst, objs):
        # Reference: Central MET minus the shift of each of the source's objects relative to
        # Central, in px and py.
        terms = " + ".join(
            f"ROOT::VecOps::Sum(v_ops_px({o}_p4_{syst}) - v_ops_px({o}_p4_{central}))"
            for o in objs
        )
        terms_y = terms.replace("v_ops_px", "v_ops_py")
        df = self.df.Define(
            "dx",
            f"{MET_TYPE}_p4_{syst}.Px() - ({MET_TYPE}_p4_{central}.Px() - ({terms}))",
        ).Define(
            "dy",
            f"{MET_TYPE}_p4_{syst}.Py() - ({MET_TYPE}_p4_{central}.Py() - ({terms_y}))",
        )
        worst = max(
            max(abs(x) for x in df.Take["double"]("dx").GetValue()),
            max(abs(y) for y in df.Take["double"]("dy").GetValue()),
        )
        self.assertLess(
            worst, 1e-9, f"{syst}: MET differs from the reference by {worst}"
        )

    def test_central_carries_every_central_correction(self):
        self._check_central(self.df, list(OBJECTS))

    def _check_central(self, df, objs):
        terms = " + ".join(
            f"ROOT::VecOps::Sum(v_ops_px({o}_p4_{central}) - v_ops_px({o}_p4_{nano}))"
            for o in objs
        )
        terms_y = terms.replace("v_ops_px", "v_ops_py")
        df = df.Define(
            "dx",
            f"{MET_TYPE}_p4_{central}.Px() - ({MET_TYPE}_p4_{nano}.Px() - ({terms}))",
        ).Define(
            "dy",
            f"{MET_TYPE}_p4_{central}.Py() - ({MET_TYPE}_p4_{nano}.Py() - ({terms_y}))",
        )
        worst = max(
            max(abs(x) for x in df.Take["double"]("dx").GetValue()),
            max(abs(y) for y in df.Take["double"]("dy").GetValue()),
        )
        self.assertLess(worst, 1e-9)

    def test_shifted_met_is_central_met_plus_the_source_shift(self):
        for source, objs in SOURCES.items():
            met_objs = [o for o in objs if o in OBJECTS]
            if not met_objs:
                continue
            for scale in getScales(source):
                self._check(getSystName(source, scale), met_objs)

    def test_source_without_met_objects_defines_no_met(self):
        for scale in getScales("FatJetOnly"):
            syst = getSystName("FatJetOnly", scale)
            self.assertNotIn(f"{MET_TYPE}_p4_{syst}", self.columns)
        self.assertNotIn("MET", self.source_dict["FatJetOnly"])
        self.assertIn("MET", self.source_dict["EleES"])

    def test_data_has_central_only(self):
        df = ROOT.RDataFrame(1).Define(
            f"{MET_TYPE}_p4_{nano}", f"{LV}(40., 0., 1., 0.)"
        )
        df = df.Define(f"Jet_p4_{nano}", _rvec_expr("Jet", "1.0"))
        df = df.Define(f"Jet_p4_{central}", _rvec_expr("Jet", "1.1"))
        df = df.Define(f"Jet_p4_{central}_delta", f"Jet_p4_{central} - Jet_p4_{nano}")
        df, source_dict = METCorrProducer().getMET(df, {central: ["Jet"]}, MET_TYPE)
        self.assertEqual(source_dict, {central: ["Jet", "MET"]})
        self._check_central(df, ["Jet"])


UNCL = METCorrProducer.unclusteredSource
# The NanoAOD MET with the unclustered energy shifted, built from px/py offsets on the NanoAOD MET:
# a true antisymmetric shift +-(DX, DY) plus a same-side offset (OX, OY) on both Up and Down, as
# the PuppiMET slimmer adds a Type-1 difference to both. Different per event.
DX, DY = "(0.9 + 0.05 * rdfentry_)", "(-0.4)"
OX, OY = "(rdfentry_ % 3 == 0 ? 7.5 : 0.)", "(rdfentry_ % 3 == 0 ? -4.0 : 0.)"


def _add_unclustered_branches(df, offset=True):
    ox, oy = (OX, OY) if offset else ("0.", "0.")
    nano_p4 = f"{MET_TYPE}_p4_{nano}"
    for scale, sign in [("Up", "+"), ("Down", "-")]:
        px = f"({nano_p4}.px() {sign} {DX} + {ox})"
        py = f"({nano_p4}.py() {sign} {DY} + {oy})"
        df = df.Define(
            f"{MET_TYPE}_ptUnclustered{scale}",
            f"static_cast<float>(std::hypot({px}, {py}))",
        ).Define(
            f"{MET_TYPE}_phiUnclustered{scale}",
            f"static_cast<float>(std::atan2({py}, {px}))",
        )
    return df


def _max_abs(df, expr):
    return max(abs(x) for x in df.Define("v_", expr).Take["double"]("v_").GetValue())


class TestMetUnclustered(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        df, source_dict = _build_frame()
        df, cls.source_dict_in = METCorrProducer().getMET(df, source_dict, MET_TYPE)
        cls.source_dict_before = {k: list(v) for k, v in cls.source_dict_in.items()}
        cls.df, cls.source_dict = METCorrProducer().getUnclusteredVariations(
            _add_unclustered_branches(df), cls.source_dict_in, MET_TYPE
        )

    def _check_shift(self, df, base):
        # Reference: base MET +- (DX, DY), whatever the same-side offset. Inputs are floats.
        for scale, sign in [("Up", "+"), ("Down", "-")]:
            syst = getSystName(UNCL, scale)
            for c, d in [("px", DX), ("py", DY)]:
                worst = _max_abs(
                    df, f"{MET_TYPE}_p4_{syst}.{c}() - ({base}.{c}() {sign} {d})"
                )
                self.assertLess(worst, 1e-3, f"{syst} {c}: off by {worst}")

    def test_variation_is_central_plus_the_half_difference(self):
        self._check_shift(self.df, f"{MET_TYPE}_p4_{central}")

    def test_same_side_offset_cancels(self):
        up, down = (f"{MET_TYPE}_p4_{getSystName(UNCL, s)}" for s in ["Up", "Down"])
        cen = f"{MET_TYPE}_p4_{central}"
        for c in ["px", "py"]:
            worst = _max_abs(self.df, f"{up}.{c}() + {down}.{c}() - 2 * {cen}.{c}()")
            self.assertLess(worst, 1e-3, c)

    def test_variation_shifts_the_met(self):
        for scale in getScales(UNCL):
            syst = getSystName(UNCL, scale)
            expr = f"{MET_TYPE}_p4_{syst}.pt() - {MET_TYPE}_p4_{central}.pt()"
            self.assertGreater(_max_abs(self.df, expr), 0.5)

    def test_source_shifts_only_the_met_and_input_is_not_modified(self):
        self.assertEqual(self.source_dict[UNCL], ["MET"])
        self.assertEqual(getScales(UNCL), ["Up", "Down"])
        self.assertEqual(self.source_dict_in, self.source_dict_before)
        self.assertNotIn(UNCL, self.source_dict_in)

    def test_without_object_corrections_the_base_is_the_nano_met(self):
        df = ROOT.RDataFrame(N_EVENTS).Define(
            f"{MET_TYPE}_p4_{nano}", f"{LV}(50 + 2.0 * rdfentry_, 0., 0.3, 0.)"
        )
        df, _ = METCorrProducer().getUnclusteredVariations(
            _add_unclustered_branches(df), {central: []}, MET_TYPE
        )
        self._check_shift(df, f"{MET_TYPE}_p4_{nano}")

    def test_missing_branches_raise_and_are_all_listed(self):
        df = ROOT.RDataFrame(1).Define(
            f"{MET_TYPE}_p4_{nano}", f"{LV}(40., 0., 1., 0.)"
        )
        df = df.Define(f"{MET_TYPE}_ptUnclusteredUp", "41.f")
        source_dict = {central: []}
        with self.assertRaises(RuntimeError) as ctx:
            METCorrProducer().getUnclusteredVariations(df, source_dict, MET_TYPE)
        for name in ["phiUnclusteredUp", "ptUnclusteredDown", "phiUnclusteredDown"]:
            self.assertIn(f"{MET_TYPE}_{name}", str(ctx.exception))
        self.assertNotIn("disabled_corrections", str(ctx.exception))
        self.assertEqual(source_dict, {central: []})

    def test_bad_inputs_keep_the_central_met(self):
        # Non-finite inputs (a NanoAOD anomaly in 2022/2022EE MC) or a negative pt: no shift.
        bad = {
            "nan_pt_up": ('std::nanf("")', "1.f", "40.f", "1.f"),
            "nan_phi_down": ("41.f", "1.f", "40.f", 'std::nanf("")'),
            "inf_pt_down": (
                "41.f",
                "1.f",
                "std::numeric_limits<float>::infinity()",
                "1.f",
            ),
            "negative_pt": ("-1.f", "1.f", "40.f", "1.f"),
        }
        for case, (pt_u, phi_u, pt_d, phi_d) in bad.items():
            df = ROOT.RDataFrame(1).Define(
                f"{MET_TYPE}_p4_{nano}", f"{LV}(40., 0., 1., 0.)"
            )
            df = (
                df.Define(f"{MET_TYPE}_ptUnclusteredUp", pt_u)
                .Define(f"{MET_TYPE}_phiUnclusteredUp", phi_u)
                .Define(f"{MET_TYPE}_ptUnclusteredDown", pt_d)
                .Define(f"{MET_TYPE}_phiUnclusteredDown", phi_d)
            )
            df, _ = METCorrProducer().getUnclusteredVariations(
                df, {central: []}, MET_TYPE
            )
            for scale in ["Up", "Down"]:
                syst = getSystName(UNCL, scale)
                for c in ["pt", "phi"]:
                    expr = f"{MET_TYPE}_p4_{syst}.{c}() - {MET_TYPE}_p4_{nano}.{c}()"
                    self.assertEqual(_max_abs(df, expr), 0.0, f"{case} {syst} {c}")


GLOBAL_PARAMS_UNCL = {
    "era": "Run3_2022",
    "met_type": MET_TYPE,
    "nanoAODVersions": {"data": "22Sep23", "mc": "v12"},
    "corrections": {"metUnclustered": {"stage": "AnaTuple"}},
}


def _make_corrections(isData, stage="AnaTuple", global_params=GLOBAL_PARAMS_UNCL):
    import copy
    import types

    from Corrections.Corrections import Corrections

    setup = types.SimpleNamespace(
        global_params=copy.deepcopy(global_params), law_run_version="test"
    )
    return Corrections(
        setup=setup,
        stage=stage,
        dataset_name="ZZZ",
        dataset_cfg={},
        process_name="VVV",
        process_cfg={},
        processors={},
        isData=isData,
        trigger_class=None,
    )


class TestMetUnclusteredWiring(unittest.TestCase):
    """Corrections.applyScaleUncertainties with metUnclustered configured."""

    @classmethod
    def setUpClass(cls):
        _setup_root()

    def _frame(self):
        df = ROOT.RDataFrame(N_EVENTS).Define(
            f"{MET_TYPE}_p4_{nano}", f"{LV}(50 + 2.0 * rdfentry_, 0., 0.3, 0.)"
        )
        return _add_unclustered_branches(df)

    def test_mc_gets_the_two_trees(self):
        df, syst_dict = _make_corrections(False).applyScaleUncertainties(
            self._frame(), [MET_TYPE]
        )
        self.assertEqual(
            syst_dict,
            {
                central: (central, central),
                f"{UNCL}Up": (UNCL, "Up"),
                f"{UNCL}Down": (UNCL, "Down"),
            },
        )
        self._check(df)

    def _check(self, df):
        for scale, sign in [("Up", "+"), ("Down", "-")]:
            syst = getSystName(UNCL, scale)
            worst = _max_abs(
                df,
                f"{MET_TYPE}_p4_{syst}.px() - ({MET_TYPE}_p4_{central}.px() {sign} {DX})",
            )
            self.assertLess(worst, 1e-3)

    def test_data_gets_central_only_without_reading_the_branches(self):
        df = ROOT.RDataFrame(1).Define(
            f"{MET_TYPE}_p4_{nano}", f"{LV}(40., 0., 1., 0.)"
        )
        df, syst_dict = _make_corrections(True).applyScaleUncertainties(df, [MET_TYPE])
        self.assertEqual(syst_dict, {central: (central, central)})

    def test_other_stage_is_refused(self):
        # Allowed where applyScaleUncertainties runs: AnaTuple, AnalysisCache, HistTuple.
        params = dict(GLOBAL_PARAMS_UNCL)
        params["corrections"] = {
            "metUnclustered": {"stages": ["AnaTuple", "AnaTupleMerge"]}
        }
        with self.assertRaisesRegex(RuntimeError, "metUnclustered"):
            _make_corrections(False, stage="AnaTupleMerge", global_params=params)
        _make_corrections(False, stage="AnaTuple", global_params=params)


if __name__ == "__main__":
    unittest.main()
