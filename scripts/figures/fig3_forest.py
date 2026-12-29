"""Paper Fig. 2: Registration 1 (osf.io/s6w9c) confirmatory forest plot.
Aggregates only (results/c2c1_registration1.json, written by scripts/paper_c2c1.py export).
Writes paper/figures/fig3_forest.svg; convert with scripts/figures/svg2pdf.py.
Layout and encoding: scripts/figures/forest_svg.py.
"""
import json
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # -I drops the script dir
from forest_svg import render  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "results" / "c2c1_registration1.json"
OUT = ROOT / "paper" / "figures" / "fig3_forest.svg"
NAMES = {"P2": "SNCA (P2)", "P3": "OXPHOS (P3)", "P4": "Lysosome (P4)"}
FAMILIES = [("H1", "H1  MDS-UPDRS III slope (OFF state)"),
            ("H2", "H2  DaTscan putamen SBR slope"),
            ("H3_SAA", "H3  CSF α-syn SAA status"),
            ("H3_NSDISS", "H3  NSD-ISS stage")]


def main():
    t = json.load(open(SRC))["tests"]
    rows = []
    for fam, title in FAMILIES:
        rows.append(("group", title))
        for ph in ("P2", "P3", "P4"):
            v = t[fam][ph]
            c = "not_tested" if v["class"] == "dropped_by_A0-5" else v["class"]
            label = NAMES[ph] + (", failed A0-5" if c == "not_tested" else "")
            rows.append(("row", dict(label=label, cls=c, r=v["r"], lo=v["ci90"][0], hi=v["ci90"][1],
                                     n=v["n_donors"], stat=v.get("q") if c != "not_tested" else None)))
    render(rows, OUT, stat_header="q (BH)")


if __name__ == "__main__":
    main()
