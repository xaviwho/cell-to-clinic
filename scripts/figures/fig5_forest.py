"""Paper Fig. 3: Cell-to-Clinic II (osf.io/4pzxa) forest plot.
Aggregates only (results/c2c2_models_da.json). Writes paper/figures/fig5_c2c2_forest.svg;
convert with scripts/figures/svg2pdf.py. Layout and encoding: scripts/figures/forest_svg.py.
Sensitivity rows are registered re-estimates of the primary, not separate tests.
"""
import json
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I drops the script dir
from forest_svg import render  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "results" / "c2c2_models_da.json"
OUT = ROOT / "paper" / "figures" / "fig5_c2c2_forest.svg"


def row(label, v, stat="p", bold=False, force_not_tested=False):
    c = "not_tested" if force_not_tested or v.get("class") == "dropped_by_A0-5" else v["class"]
    if c == "not_tested" and v.get("class") == "dropped_by_A0-5":
        label += ", fail A0-5"
    return ("row", dict(label=label, cls=c, r=v["r"], lo=v["ci90"][0], hi=v["ci90"][1], n=v["n_donors"],
                        stat=None if c == "not_tested" else v[stat], bold=bold))


def main():
    r = json.load(open(SRC))
    s, sec = r["sensitivity"], r["secondary"]
    R = [("group", "Primary H1-DA: MDS-UPDRS III slope"),
         row("SNCA in DA neurons (D2)", r["H1_DA_primary"], bold=True),
         ("group", "Sensitivity analyses of primary"),
         row("Old DA label (TH ≥ 1 UMI)", s["S1_old_label"]["H1_DA_primary"]),
         row("Composition-adjusted", s["S2_composition_adjusted"]["H1_DA_primary"]),
         row("Idiopathic PD only", s["S3_idiopathic"]["H1_DA_primary"]),
         row("Five-level batch covariate", s["S4_batch"]["H1_DA_primary"]),
         row("First 5 years after diagnosis", s["S6_first_5y"]["H1_DA_primary"]),
         ("group", "Secondary family (BH, 6 tests)")]
    for key, label in [("H1_D4", "Lysosome (D4): MDS-UPDRS III"), ("H2_D2", "SNCA (D2): putamen SBR"),
                       ("H2_D4", "Lysosome (D4): putamen SBR"), ("H3_SAA_D2", "SNCA (D2): SAA status"),
                       ("H3_SAA_D4", "Lysosome (D4): SAA status"), ("H3_NSDISS_D2", "SNCA (D2): NSD-ISS stage"),
                       ("H3_NSDISS_D4", "Lysosome (D4): NSD-ISS stage")]:
        R.append(row(label, sec[key], stat="q"))
    R += [("group", "H4 day-65 bulk RNA: MDS-UPDRS III"),
          row("OXPHOS, composition-adjusted", r["H4_bulk_oxphos"]),
          ("group", "Not tested: failed G-icc")]
    for k, label in [("D1", "DA fraction (D1): MDS-UPDRS III"), ("D3", "OXPHOS in DA (D3): MDS-UPDRS III")]:
        R.append(row(label, r["not_tested_descriptive_H1"][k], force_not_tested=True))
    render(R, OUT, stat_header="p or q")


if __name__ == "__main__":
    main()
