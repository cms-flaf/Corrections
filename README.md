# Corrections

Various MC corrections.
Code is partially based on https://gitlab.cern.ch/cms-phys-ciemat

## How a correction is attached to a dataframe

A `Corrections` instance is created for one dataset, era and stage, and creates its producers
(`pu.py`, `jet.py`, …) on first use. Each producer creates its C++ providers as ordinary objects
through `CorrectionsCore.CppProvider`, and refers to them in RDataFrame expressions through the
provider's `ref`, a `const` pointer to that object:

```python
self.provider = CppProvider("correction::puCorrProvider", json_file, json_name)
df = df.Define("weight_pu_Central", f"{self.provider.ref}->getWeight(::correction::UncScale::Central, Pileup_nTrueInt)")
```

The C++ classes are declared once per process (`declareProviderHeader`); several Run 3 eras in
one process each get their own objects. Trigger corrections exist for the Run 3 eras only:
`Corrections.trg` raises for any other era. Since `ref` holds the object's address, the
`Corrections` instance must live as long as every dataframe built with it.

`era` is the FLAF era (`Run3_2022`, …) and `campaign` the POG campaign of the correction files
(`2022_Summer22`, …); `CorrectionsCore.campaign_names` maps one onto the other.

## Kinematic corrections downstream of the AnaTuple

The kinematic corrections (`Corrections.kinematic_corrections`: tauES, eleES, JEC, JER, muScaRe,
metUnclustered, fatjet_mass)
change object four-momenta and, through them, MET (metUnclustered: MET alone; fatjet_mass: the AK8
jet mass alone; variations only);
`applyScaleUncertainties` defines their Central values and variations. They are usually configured at stage `AnaTuple`.
- To compute the kinematic variations at AnalysisCache and HistTuple, on an anaTuple that keeps
  their inputs, the analysis adds those stages to their `stages` (FLAF stops a job that computes
  variations at a stage they do not list). The stage-keyed muScaRe options (`scare_enabled`,
  `fsr_enabled`) are read for each stage: a downstream stage reproduces the AnaTuple values only if
  they are set for it too.
- `kinematicRecord()` describes what they apply at the instance's stage: per correction its options
  (stage-keyed muScaRe options resolved for the stage) and the constructor arguments of its C++
  provider, payload files with their SHA-256, plus the `met_type` that carries them into MET.
  `kinematicRecordKey()` drops the payload paths, which differ between job directories. FLAF
  stores the record in the anaTuple and compares it downstream.
- `kinematicInputBranches()` lists the columns they read, beyond the four-momenta built by FLAF's
  `CreateRecoP4`. An anaTuple has to keep these columns for the variations to be computed on it.
- The other corrections are classified as `object_dependent_corrections` or
  `event_level_corrections`.
  - Object-dependent corrections (weights, and the bosonic recoil of MET) read reconstructed
    objects, so they have to be evaluated on the objects of the variation they act on.
  - `test_kinematic_corrections.py` checks that every correction name the code refers to is
    classified.

Tests: `test_no_global_state.py` and `test_electron_id_sf_year.py` read the sources only; the
other `test_*.py` need ROOT, correctionlib, `FLAF_PATH` and /cvmfs (an analysis environment).
The `repo-sanity-checks` workflow runs `test_no_global_state.py` on every pull request, and FLAF's
`run_tools/check_era_rename.py` (at the FLAF commit pinned in `repo-sanity-checks.yaml`) for
leftovers of the `period` → `era` rename and its era-scope rules. The `test_corrections` job of
the integration pipeline
([cms-flaf/flaf_integration](https://gitlab.cern.ch/cms-flaf/flaf_integration)) runs every
`test_*.py`, one process per file, in the environment of the first active analysis's build and
against the Corrections version that build checks out; it fails if that version has no
`test_*.py`.
