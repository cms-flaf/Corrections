"""Kinematic corrections applied downstream of the AnaTuple production.

- apply_kinematic_corrections adds the kinematic corrections of the configuration to to_apply at
  any stage, and nothing else; without it, to_apply is what the stages say (today's behaviour).
- muScaRe can be applied at any stage.
- Every correction name the code refers to is classified as kinematic, object-dependent or
  event-level.
- kinematicInputBranches lists the columns the kinematic corrections read.
- The data JEC needs no run letter in the eras whose data tags carry none, so the merged "data"
  dataset of the analysis stages works there.

Needs ROOT and an importable FLAF (run inside an analysis environment, source env.sh).
"""

import copy
import os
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

KINEMATIC = {"tauES", "eleES", "JEC", "JER", "muScaRe"}


def make_corrections(
    stage,
    apply_kinematic_corrections=None,
    global_params=GLOBAL_PARAMS,
    dataset_cfg=None,
    process_name="TT",
    isData=False,
):
    setup = types.SimpleNamespace(global_params=global_params, law_run_version="test")
    kwargs = {}
    if apply_kinematic_corrections is not None:
        kwargs["apply_kinematic_corrections"] = apply_kinematic_corrections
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
        **kwargs,
    )


class StageGating(unittest.TestCase):
    def test_default_is_unchanged(self):
        # Must not break: without the flag, a HistTuple instance applies only what its stages say.
        self.assertEqual(set(make_corrections("HistTuple").to_apply), {"btag"})
        self.assertEqual(
            set(make_corrections("AnaTuple").to_apply),
            set(GLOBAL_PARAMS["corrections"]),
        )

    def test_flag_adds_kinematic_corrections_only(self):
        corrections = make_corrections("HistTuple", apply_kinematic_corrections=True)
        self.assertEqual(set(corrections.to_apply), KINEMATIC | {"btag"})
        # The configured parameters come with them.
        self.assertTrue(corrections.to_apply["JER"]["apply_jet_horns_fix"])

    def test_flag_keeps_disabled_and_process_filters(self):
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["tauES"]["processes"] = ["DY"]
        dataset_cfg = {"disabled_corrections": {"v12": ["eleES"]}}
        corrections = make_corrections(
            "HistTuple",
            apply_kinematic_corrections=True,
            global_params=params,
            dataset_cfg=dataset_cfg,
        )
        self.assertNotIn("tauES", corrections.to_apply)
        self.assertNotIn("eleES", corrections.to_apply)
        self.assertIn("JEC", corrections.to_apply)


class MuScaReStage(unittest.TestCase):
    def test_muscare_runs_at_histtuple(self):
        corrections = make_corrections("HistTuple", apply_kinematic_corrections=True)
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
        self.assertFalse({c for c in columns if c.startswith("Gen")})
        self.assertNotIn("Tau_genMatch", columns)

    def test_fsr_and_id_selection(self):
        params = copy.deepcopy(GLOBAL_PARAMS)
        params["corrections"]["muScaRe"]["fsr_enabled"] = {"HistTuple": True}
        params["corrections"]["muScaRe"][
            "id_selection"
        ] = "Muon_mediumId && Muon_pt > 3"
        corrections = make_corrections(
            "HistTuple", apply_kinematic_corrections=True, global_params=params
        )
        columns = set(corrections.kinematicInputBranches())
        self.assertIn("Muon_mediumId", columns)
        self.assertIn("Muon_pt", columns)
        self.assertNotIn("Muon_looseId", columns)
        self.assertTrue({"Muon_fsrPhotonIdx", "FsrPhoton_pt"} <= columns)
        # The fsr flag is stage-keyed: at AnaTuple it is off here.
        at_anatuple = set(
            make_corrections("AnaTuple", global_params=params).kinematicInputBranches()
        )
        self.assertNotIn("FsrPhoton_pt", at_anatuple)

    def test_no_kinematic_corrections(self):
        self.assertEqual(make_corrections("HistTuple").kinematicInputBranches(), [])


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
