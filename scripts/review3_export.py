"""Public export of the review-3 aggregates (user decision 2026-12-29: merge batch 1 into batch 2).

Reads   data/derived/review3_batch_model.json (local, git-ignored; written by review3_batch_model.py)
Writes  results/c2c2_review3.json (committed)

In "batch_structure", batches 1 and 2 are pooled into one group "1-2", so that no published per-batch
summary rests on fewer than 5 donors. Pooling is exact: n = n1 + n2, the combined mean, and the
combined SD from the within- and between-group sums of squares; shares are donor-weighted means.
Everything else (model estimates, including leave-one-batch-out fits) is copied unchanged.
"""
import json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "derived" / "review3_batch_model.json"
DST = ROOT / "results" / "c2c2_review3.json"
MERGE, LABEL, MIN_N = ("1", "2"), "1-2", 5


def pool(a, b, na, nb):
    n = na + nb
    m = (na * a["mean"] + nb * b["mean"]) / n
    ss = sum((k - 1) * (s["sd"] or 0.0) ** 2 + k * (s["mean"] - m) ** 2 for s, k in ((a, na), (b, nb)))
    return {"mean": m, "sd": (ss / (n - 1)) ** 0.5}


def merge(g1, g2):
    n1, n2 = g1["n_donors"], g2["n_donors"]
    out = {"n_donors": n1 + n2, "merged_from": list(MERGE)}
    for k, v in g1.items():
        if k == "n_donors":
            continue
        out[k] = pool(v, g2[k], n1, n2) if isinstance(v, dict) else (n1 * v + n2 * g2[k]) / (n1 + n2)
    return out


def main():
    r = json.load(open(SRC))
    bs = r["batch_structure"]
    if LABEL not in bs:
        merged = merge(bs.pop(MERGE[0]), bs.pop(MERGE[1]))
        r["batch_structure"] = {LABEL: merged, **bs}
    small = [k for k, v in r["batch_structure"].items() if v["n_donors"] < MIN_N]
    if small:
        sys.exit(f"batch group(s) with < {MIN_N} donors remain: {small}; nothing written")
    r["export_note"] = "batches 1 and 2 pooled in batch_structure (exact pooling); see scripts/review3_export.py"
    json.dump(r, open(DST, "w"), indent=1)
    print("written", DST.relative_to(ROOT), "| batch groups:", {k: v["n_donors"] for k, v in r["batch_structure"].items()})


if __name__ == "__main__":
    main()
