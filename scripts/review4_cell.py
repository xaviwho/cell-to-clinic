"""EXPLORATORY, POST HOC (review4-v1.0.0). Cell-side checks requested in the fourth (three-reviewer) review,
2026-12-29. NO clinical data. RUN BY THE USER in their own terminal; Claude reads only the aggregate output.

Steps (run one or all):
  thresholds  DA-label threshold sweep. For each DA-score threshold t in T_GRID (the calibrated t* = -0.10
              and stricter values), recompute per run the number of DA neurons and D2 = SNCA log2(CPM+1) in
              the DA-neuron pseudobulk, from the cell scores already stored by da_relabel.py
              (data/derived/da_relabel/scores) and the same QC (da_relabel.qc_and_norm). Checks that D2 at
              t* reproduces lines_da.csv. Reports per t: median DA cells per run, runs below the G-cells
              threshold, D2's FOUNDIN ICC (control runs vs donor lines, as G-icc), and D2's correlation with
              D2 at t*. Per-run values go ONLY to data/derived/review4/d2_thresholds.csv (local), which
              review4_clinical.py reads for the linkage refits.
  eqtl        G-eQTL on the pairs testable in ALL three pseudobulks (new label, old label, all cells), so
              that kappa and pi1 are compared on one set of pairs; adds the Pearson correlation of the
              FOUNDIN and Jerber effect sizes. Same model, alignment and null as eqtl_replication.py
              (functions imported unchanged).
  a04         A0-4 cross-validation details (day0_gate_v2.py functions imported unchanged, same inputs):
              distribution of the 100 per-repeat CV AUCs, folds skipped, low-yield lines per test fold,
              pooled out-of-fold AUC, permutation null (mean, 95th percentile), and a stratified-fold
              sensitivity (not registered). Checks that the mean CV AUC reproduces the committed 0.72.
Output: data/derived/review4/review4_cell.json and results/c2c_review4_cell.json (identical, aggregates only).
Usage:
  python scripts/review4_cell.py --step thresholds
  python scripts/review4_cell.py --step eqtl
  python scripts/review4_cell.py --step a04 --table-s3 <Table S3> [--norm <normalizedCountTable.tsv>] [--scrn-summary <csv>]
  (--step all needs all of these.)
"""
from __future__ import annotations

import argparse, json, subprocess, sys, time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "derived" / "review4"
RES = ROOT / "results" / "c2c_review4_cell.json"
VERSION = "1.0.0"
T_GRID = [-0.10, -0.05, 0.00, 0.05, 0.10, 0.15, 0.20]
MIN_DA = 100


def progress(s):
    print(time.strftime("%H:%M:%S"), s, flush=True)


# ---------------------------------------------------------------- thresholds
def thresholds():
    import da_relabel as dr
    from scrn_per_run import find_runs
    from phenotypes import load_config, parse_runs
    from gates_prelink import icc
    cfg = load_config()
    gene = cfg["P2_gene"]
    lines_da = pd.read_csv(ROOT / "data/derived/phenotypes_da/lines_da.csv")
    t_star = json.load(open(dr.OUT / "da_relabel.json"))["calibration"]["t"]
    grid = sorted(set([round(t_star, 3)] + T_GRID))
    runs = find_runs(ROOT / "data" / "unpacked")
    rows = []
    for i, (run, h5) in enumerate(sorted(runs.items())):
        counts, bc, genes, tot = dr.qc_and_norm(h5)
        z = np.load(dr.OUT / "scores" / f"{run}.npz")
        if len(z["score"]) != len(bc):
            raise SystemExit("stored scores do not match the QC cells of a run; stopping")
        gi = np.flatnonzero(genes.astype(str) == gene)
        if len(gi) == 0:
            raise SystemExit(f"{gene} not found in a run")
        g_counts = np.asarray(counts[:, gi].sum(1)).ravel()
        lib = np.asarray(counts.sum(1)).ravel()
        for t in grid:
            da = z["neuron"] & (z["score"] > t)
            tot_da = lib[da].sum()
            d2 = float(np.log2(g_counts[da].sum() / tot_da * 1e6 + 1)) if tot_da > 0 else np.nan
            rows.append({"run": run, "t": t, "n_da": int(da.sum()), "D2": d2})
        progress(f"thresholds {i + 1}/{len(runs)}")
    T = pd.DataFrame(rows)
    T = T.merge(parse_runs(T.run.unique())[["run", "is_control"]], on="run")
    OUT.mkdir(parents=True, exist_ok=True)
    T.to_csv(OUT / "d2_thresholds.csv", index=False)
    # reproduction check at t*
    ref = lines_da.set_index("run")["D2"]
    at = T[T.t == round(t_star, 3)].set_index("run")
    ok = ref.notna() & ref.index.isin(at.index)
    diff = float(np.nanmax(np.abs(at.loc[ref.index[ok], "D2"].to_numpy() - ref[ok].to_numpy())))
    if diff > 1e-6:
        raise SystemExit(f"D2 at t* does not reproduce lines_da.csv (max diff {diff:.2e}); stopping")
    base = at["D2"]
    out = {"t_star": t_star, "grid": grid, "reproduces_lines_da_max_abs_diff": diff, "per_t": {}}
    for t, g in T.groupby("t"):
        g = g.set_index("run")
        okc = g.n_da >= MIN_DA
        don, ctl = g[~g.is_control & okc], g[g.is_control & okc]
        r = icc(don.D2, ctl.D2)
        common = don.index.intersection(base.index)
        out["per_t"][f"{t:.3f}"] = {
            "median_da_cells_per_run": float(g.n_da.median()), "runs_below_g_cells": int((~okc).sum()),
            "donor_lines_below_g_cells": int((~g.is_control & ~okc).sum()),
            "icc_foundin": r.get("icc"), "icc_ci95": r.get("ci95"), "n_donor": r.get("n_donor"), "n_within": r.get("n_within"),
            "corr_with_D2_at_t_star": float(np.corrcoef(don.loc[common, "D2"], base.loc[common])[0, 1]) if len(common) > 3 else None}
    return out


# ---------------------------------------------------------------- eqtl common pairs
def testable_genes(lead, expr, G, snps):
    import eqtl_replication as eq
    key = {(c, p): j for j, (c, p) in enumerate(zip(snps.chr, snps.pos))}
    G = G.astype(float); G[G < 0] = np.nan
    ok = set()
    for r in lead.itertuples(index=False):
        if r.feature_id not in expr.columns:
            continue
        j = key.get((int(r.snp_chromosome), int(r.snp_position)))
        if j is None or eq.align(r.ref, r.alt, r.assessed_allele, snps.a1[j], snps.a2[j]) == 0:
            continue
        x = G[:, j]
        if np.isfinite(x).sum() >= 30 and np.nanstd(x) > 0:
            ok.add(r.feature_id)
    return ok


def effect_corr(lead, expr, G, snps, gpcs):
    import eqtl_replication as eq
    C = np.c_[gpcs[:, :3], eq.expression_pcs(expr)]
    key = {(c, p): j for j, (c, p) in enumerate(zip(snps.chr, snps.pos))}
    G = G.astype(float); G[G < 0] = np.nan
    bf, bj = [], []
    for r in lead.itertuples(index=False):
        j = key[(int(r.snp_chromosome), int(r.snp_position))]
        s = eq.align(r.ref, r.alt, r.assessed_allele, snps.a1[j], snps.a2[j])
        x = G[:, j] if s == 1 else 2 - G[:, j]
        ok = np.isfinite(x)
        b, _ = eq.ols_t(expr[r.feature_id].to_numpy()[ok], x[ok], C[ok])
        bf.append(b); bj.append(r.beta)
    return float(np.corrcoef(bf, bj)[0, 1]) if len(bf) > 2 else None


def eqtl():
    import eqtl_replication as eq
    lead = pd.read_csv(eq.OUT / "jerber_leads.tsv", sep="\t")
    snps = pd.read_csv(ROOT / "data/derived/geno/snps.tsv", sep="\t")
    sym2ens = eq.symbol_to_ensembl()
    inputs = {k: eq.foundin_inputs(k, sym2ens) for k in ("new", "old", "all")}
    sets = {k: testable_genes(lead, *v[:2], snps) for k, v in inputs.items()}
    common = set.intersection(*sets.values())
    lc = lead[lead.feature_id.isin(common)]
    out = {"n_testable": {k: len(v) for k, v in sets.items()}, "n_common": len(common), "per_label": {}}
    for k, (expr, G, gpcs) in inputs.items():
        r = eq.replicate_one(lc, expr, G, snps, gpcs, np.random.default_rng(eq.SEED))
        r["effect_corr_with_jerber"] = effect_corr(lc, expr, G, snps, gpcs)
        out["per_label"][k] = r
        progress(f"eqtl {k}: {r.get('n_tested')} pairs")
    return out


# ---------------------------------------------------------------- A0-4 details
def load_a04(a):
    """Same construction as day0_gate_v2.main (copied; that script builds X, y inside main)."""
    import day0_gate_v2 as g
    from scrn_gate import num, read_table
    cols = pd.read_csv(a.norm, sep="\t", nrows=0).columns
    meta = pd.Series(cols[1:]).str.extract(r"^RNAB_(PPMI\d+)(B\w+?)?_(\d+)_da0_v(\d+)$")
    meta.columns = ["patno", "bsfx", "cdi", "ver"]
    meta["col"] = cols[1:]
    meta = meta.dropna(subset=["patno"])
    meta = meta[meta["bsfx"].isna()]
    meta["ver"] = meta["ver"].astype(int)
    meta = meta.sort_values("ver").groupby("patno").tail(1)
    s = pd.read_csv(a.scrn_summary)
    s["patno"] = s["run"].str.extract(r"^SCRN_(PPMI\d+)")[0]
    ctrl = set(s.groupby("patno").size()[lambda x: x > 1].index)
    meta = meta[~meta["patno"].isin(ctrl)]
    s3 = read_table(a.table_s3)
    s3["cdi"] = s3["FOUNDIN_ID"].astype(str).str.extract(r"(\d+)")[0]
    s3["da"] = num(s3["Dopaminergic Neurons"])
    s3 = s3.groupby("cdi").filter(lambda q: len(q) == 1).set_index("cdi")
    meta = meta[meta["cdi"].isin(s3.index)].set_index("patno")
    norm = pd.read_csv(a.norm, sep="\t", index_col=0, usecols=[cols[0]] + meta["col"].tolist())[meta["col"]]
    keep = norm.mean(axis=1) >= g.MIN_MEAN_NORM
    X = norm[keep].T.to_numpy(float)
    y = (s3.loc[meta["cdi"], "da"].to_numpy(float) >= g.DA_CUTOFF).astype(float)
    return X, y


def cv_detail(X, y, seed, stratified=False):
    import day0_gate_v2 as g
    if stratified:
        rng = np.random.default_rng(seed)
        f = np.empty(len(y), int)
        for c in (0, 1):
            idx = rng.permutation(np.flatnonzero(y == c))
            f[idx] = np.arange(len(idx)) % g.N_SPLITS
    else:
        f = g.folds(len(y), seed)
    aucs, w, skipped, low = [], [], 0, []
    for k in range(g.N_SPLITS):
        te, tr = f == k, f != k
        low.append(int((y[te] == 0).sum()))
        if y[tr].min() == y[tr].max() or not (0 < y[te].sum() < te.sum()):
            skipped += 1
            continue
        b0, b, mu, sd = g.enet_logistic(X[tr], y[tr])
        aucs.append(g.roc_auc_score(y[te], g.predict(X[te], b0, b, mu, sd))); w.append(te.sum())
    return (float(np.average(aucs, weights=w)) if aucs else np.nan), skipped, low


def a04(a, n_perm):
    import day0_gate_v2 as g
    X, y = load_a04(a)
    out = {"n": int(len(y)), "n_high": int(y.sum()), "n_low": int(len(y) - y.sum()), "n_genes": int(X.shape[1]),
           "params": {"alpha": g.ALPHA, "lambda": g.LAMBDA, "n_splits": g.N_SPLITS, "n_repeats": g.N_REPEATS,
                      "lambda_tuned": False, "feature_filter_outside_cv": "unsupervised (mean normalised count >= 50)"}}
    for name, strat in (("registered_unstratified", False), ("stratified_sensitivity", True)):
        r = [cv_detail(X, y, g.SEED + i, strat) for i in range(g.N_REPEATS)]
        aucs = np.array([x[0] for x in r]); low = np.array([v for x in r for v in x[2]])
        out[name] = {"auc_mean": float(np.nanmean(aucs)), "auc_sd": float(np.nanstd(aucs)),
                     "auc_quantiles_0_25_50_75_100": [float(q) for q in np.nanpercentile(aucs, [0, 25, 50, 75, 100])],
                     "folds_skipped": int(sum(x[1] for x in r)),
                     "low_yield_per_test_fold_min_median_max": [int(low.min()), float(np.median(low)), int(low.max())]}
        progress(f"a04 {name}: {out[name]['auc_mean']:.3f}")
    if abs(out["registered_unstratified"]["auc_mean"] - 0.72) > 0.005:
        raise SystemExit("registered CV AUC does not reproduce the committed 0.72; stopping")
    rng = np.random.default_rng(g.SEED)
    null = np.array([cv_detail(X, rng.permutation(y), g.SEED + 10_000 + k)[0] for k in range(n_perm)])
    out["permutation_null"] = {"n_perm": n_perm, "mean": float(np.nanmean(null)),
                               "p95": float(np.nanpercentile(null, 95)), "max": float(np.nanmax(null))}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", choices=["thresholds", "eqtl", "a04", "all"], default="all")
    ap.add_argument("--norm", default=str(ROOT / "data" / "unpacked_rnab" / "FOUNDIN-PD_150.9_RNAB" / "aggregated_expression" / "normalizedCountTable.tsv"))
    ap.add_argument("--scrn-summary", default=str(ROOT / "data" / "derived" / "scrn" / "summary.csv"))
    ap.add_argument("--table-s3")
    ap.add_argument("--perms", type=int, default=200)
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "review4_cell.json"
    res = json.load(open(path)) if path.exists() else {"label": "EXPLORATORY, POST HOC (review 4)", "version": VERSION}
    if a.step in ("thresholds", "all"):
        res["thresholds"] = thresholds()
    if a.step in ("eqtl", "all"):
        res["eqtl_common_pairs"] = eqtl()
    if a.step in ("a04", "all"):
        if not a.table_s3 or not Path(a.norm).exists() or not Path(a.scrn_summary).exists():
            raise SystemExit("--step a04 needs --table-s3, and --norm / --scrn-summary if not at their default paths")
        res["a04_cv_details"] = a04(a, a.perms)
    res["git_commit"] = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    text = json.dumps(res, indent=1, default=float)
    if "PPMI" in text or "CDI" in text:
        raise SystemExit("an identifier pattern appears in the output; nothing written")
    path.write_text(text); RES.write_text(text)
    print("written", path, "and", RES.relative_to(ROOT), "(aggregates only)")


if __name__ == "__main__":
    main()
