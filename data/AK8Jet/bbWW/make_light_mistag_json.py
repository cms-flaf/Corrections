"""Writes ak8_light_mistag_sf_bbww.json: the AK8 H->bb tagger SF for light-flavour jets (hadronFlavour not 4 or 5).

HH_bbWW#264. No measurement yet: SF = 1 with a +-100% uncertainty in every pT bin, one independent source per bin.
The bins are those of the HHbbww SF_bb / SF_cc (300, 350, 425 GeV) plus a 200-300 GeV bin, where the H->bb SF is
not measured. A DY Z-peak template fit (muMu, Run 3 2022-23) gives an inclusive SF of 1.2 +- 1.0, consistent with 1.

Inputs: pt (clamped to the edges) and systematic. Keys per pT bin: "nominal", and "up_<bin>" / "down_<bin>" for each
bin, equal to nominal except in their own bin, so each bin is its own nuisance. To change the values, edit SF below
(per campaign key and bin) and rerun: python3 make_light_mistag_json.py
"""

import json
import os

EDGES = [200.0, 300.0, 350.0, 425.0, 20000.0]
BINS = ["pt200to300", "pt300to350", "pt350to425", "pt425toInf"]
KEYS = ["2022_preEE", "2022_postEE", "2023_preBPix", "2023_postBPix"]
# (nominal, up, down) per campaign key and pT bin
SF = {key: {b: (1.0, 2.0, 0.0) for b in BINS} for key in KEYS}


def correction(key):
    content = []
    for this_bin in BINS:
        nom, up, down = SF[key][this_bin]
        items = [{"key": "nominal", "value": nom}]
        for b in BINS:
            items.append({"key": f"up_{b}", "value": up if b == this_bin else nom})
            items.append({"key": f"down_{b}", "value": down if b == this_bin else nom})
        content.append(
            {"nodetype": "category", "input": "systematic", "content": items}
        )
    return {
        "name": f"HHbbww_{key}_SF_light",
        "description": f"AK8 particleNetWithMass_HbbvsQCD > 0.92 light-flavour SF | {key} | placeholder 1 +- 100% per pT bin",
        "version": 1,
        "inputs": [
            {"name": "pt", "type": "real", "description": "AK8 jet pT [GeV]"},
            {
                "name": "systematic",
                "type": "string",
                "description": "nominal, up_<bin>, down_<bin>",
            },
        ],
        "output": {"name": "sf", "type": "real", "description": "scale factor"},
        "data": {
            "nodetype": "binning",
            "input": "pt",
            "edges": EDGES,
            "content": content,
            "flow": "clamp",
        },
    }


if __name__ == "__main__":
    cset = {
        "schema_version": 2,
        "description": "HHbbww Run3 AK8 H->bb tagger SF for light-flavour jets (HH_bbWW#264), pT bins "
        + ", ".join(BINS),
        "corrections": [correction(k) for k in KEYS],
    }
    out = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "ak8_light_mistag_sf_bbww.json"
    )
    with open(out, "w") as f:
        json.dump(cset, f, indent=1)
        f.write("\n")
    print("wrote", out)
