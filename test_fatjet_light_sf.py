"""Light-flavour mistag SF of the AK8 H->bb tagger (FatJetCorrProducer with light_mistag, HH_bbWW#264).

The json (data/AK8Jet/bbWW/ak8_light_mistag_sf_bbww.json) is a placeholder: SF = 1 with +-100% in every pT bin of
the H->bb SF (plus 200-300 GeV), one independent source per bin. The SF acts on light jets (hadronFlavour not 4 or
5) only, each source only in its own pT bin, and it leaves the H->bb / H->cc SF columns unchanged.
Needs the analysis environment (ROOT, correctionlib, FLAF_PATH, ANALYSIS_PATH or this checkout) and /cvmfs.
"""

import os
import subprocess
import sys
import unittest

repo = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("ANALYSIS_PATH", os.path.dirname(repo) + "/")
_sys_path = list(sys.path)
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, os.path.dirname(repo))

import ROOT

from Corrections.fatjet import FatJetCorrProducer

sys.path = _sys_path

CAMPAIGN = "2022_Summer22"
BINS = ["pt200to300", "pt300to350", "pt350to425", "pt425toInf"]
# (isValid, pt, hadronFlavour, pT bin of the jet or None)
JETS = [
    (True, 250.0, 0, "pt200to300"),
    (True, 320.0, 0, "pt300to350"),
    (True, 400.0, 0, "pt350to425"),
    (True, 1500.0, 0, "pt425toInf"),
    (True, 250.0, 5, None),
    (True, 400.0, 4, None),
    (False, 250.0, 0, None),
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


def _columns(producer):
    df = ROOT.RDataFrame(len(JETS))
    for name, idx, typ in (
        ("isValid", 0, "bool"),
        ("pt", 1, "float"),
        ("hadronFlavour", 2, "int"),
    ):
        expr = f"{typ}(0)"
        for k, jet in enumerate(JETS):
            value = str(jet[idx]).lower() if typ == "bool" else str(jet[idx])
            expr = f"rdfentry_ == {k} ? {typ}({value}) : ({expr})"
        df = df.Define(f"fatbjet_{name}", expr)
    df, branches = producer.getSF(df, True, True)
    out = {}
    for b in branches:
        df = df.Define(f"{b}_d", f"double({b})")
        out[b] = df.Take["double"](f"{b}_d")
    return {b: list(v.GetValue()) for b, v in out.items()}


class TestFatJetLightSF(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        ROOT.RDataFrame(1)
        args = (CAMPAIGN, "bbWW", "particleNetWithMass_HbbvsQCD", "fatbjet")
        cls.with_light = _columns(FatJetCorrProducer(*args, light_mistag=True))
        cls.without_light = _columns(FatJetCorrProducer(*args))

    def test_central_is_one(self):
        self.assertEqual(
            self.with_light["weight_FatJetLightSF_Central"], [1.0] * len(JETS)
        )

    def test_each_source_moves_only_light_jets_in_its_bin(self):
        for b in BINS:
            up = self.with_light[f"weight_FatJetLightSF_light_{b}Up_rel"]
            down = self.with_light[f"weight_FatJetLightSF_light_{b}Down_rel"]
            for k, jet in enumerate(JETS):
                mine = jet[3] == b
                self.assertEqual(up[k], 2.0 if mine else 1.0, (b, jet))
                self.assertEqual(down[k], 0.0 if mine else 1.0, (b, jet))

    def test_hbb_columns_unchanged(self):
        for b, v in self.without_light.items():
            self.assertEqual(self.with_light[b], v, b)

    def test_off_by_default(self):
        self.assertFalse(any("Light" in b for b in self.without_light))


if __name__ == "__main__":
    unittest.main()
