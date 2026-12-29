"""EXPLORATORY, POST HOC (review4-v1.0.0). Clinical-side checks requested in the fourth (three-reviewer)
review, 2026-12-29. RUN BY THE USER in their own terminal (PPMI AI-tools policy); Claude reads only the
aggregate output. Same inputs, sample and model code as review3_batch_model.py / models_da.py (imported
unchanged): 47 PD donors after A0-3 and G-cells, OFF-state MDS-UPDRS III, >= 3 OFF visits, REML LMM with
correlated random intercept + slope and the registered fallbacks, Satterthwaite df, covariates COVS and
their x time terms. Batches 1 and 2 are pooled ("1-2") in every per-batch summary (user decision
2026-12-29), so no published group has fewer than 5 donors; model fits use the original batches.

  1  flow          donors and visits at each step; visits per donor and follow-up (median, IQR)
  2  baseline      characteristics of the 47 modelled donors (mean/SD or n); NSD-ISS stages merged so that
                   every published category has >= 5 donors
  3  off_state     OFF visits split into untreated at the exam vs treated but examined OFF (the registered
                   OFF definition takes both); per-donor composition; primary refit on untreated visits only
  4  nsd_iss       stage distribution (merged as in 2); H3 D2 with NSD-ISS dichotomised at the median stage
  5  batch_overlap per batch group: n, counts of genetic PD / female / medium E6; share of donors whose D2
                   lies inside the central 90% of the other groups' D2; standardised mean difference of each
                   covariate vs the other groups; R^2 of batch for D2 and each covariate
  6  within_batch  D2 centred within batch: (a) registered covariates, (b) + batch dummies, (c) within- and
                   between-batch D2 together (both x time), registered covariates
  7  a01_44        primary and S4 on the donors meeting the A0-1 rule (>= 3 OFF visits over >= 2 y)
  8  sbr_repeat    H2 (putamen SBR slope) on donors with >= 2 scans: registration II D2, D4 and
                   registration 1 P2-P4 (registration-1 sample: A0-3 only), next to the registered >= 1 scan
  9  boot_strat    donor bootstrap stratified by batch (resampling within each original batch), primary and
                   S4; SE, percentile 95% CI, share with the sign of the estimate (default 500 reps)
 10  thresholds    if data/derived/review4/d2_thresholds.csv exists (review4_cell.py --step thresholds):
                   primary refit with D2 at each DA-score threshold, (a) same donors, (b) G-cells at that t
Output: data/derived/review4/review4_clinical.json and results/c2c_review4_clinical.json (identical,
aggregates only; the script stops if any donor ID appears in the output).
Usage:
  python scripts/review4_clinical.py --s1 <FOUNDIN sample table> --ppmi-dir <PPMI folder> [--reps 500]
"""
from __future__ import annotations

import argparse, json, subprocess, sys, time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmm import lmm_fit_fallback, satterthwaite, tost_partial_r  # noqa: E402
from models import (COVS, CONT, A01_MIN_VISITS, EQ_BOUND, donor_table, covariate_frame, fit_long, fit_cross,  # noqa: E402
                    z, _clean)
from models_da import assemble, MIN_DA  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "derived" / "review4"
RES = ROOT / "results" / "c2c_review4_clinical.json"
VERSION = "1.0.0"
SEED = 20261231
MIN_CELL = 5
GROUP = {1: "1-2", 2: "1-2", 3: "3", 4: "4", 5: "5"}


def progress(s):
    print(time.strftime("%H:%M:%S"), s, flush=True)


# ---------------------------------------------------------------- design with several phenotype terms
def design(d, visits, pcols, covs, use_batch=False, min_visits=A01_MIN_VISITS):
    """As models.fit_long, but with one or more phenotype columns, each with its x time term.
    Columns: 1, t, P1, P1:t, P2, P2:t, ..., C, C:t. The tested P_k:t column is 3 + 2k."""
    cf = covariate_frame(d, covs, use_batch)
    ok = d[pcols].notna().all(1) & cf.notna().all(1)
    v = visits[visits.PATNO.isin(d.index[ok])].dropna(subset=["total", "t_dx"])
    cnt = v.groupby("PATNO").size()
    keep = cnt.index[cnt >= min_visits]
    v = v[v.PATNO.isin(keep)]
    dd = d.loc[keep]
    cfd = covariate_frame(dd, covs, use_batch)
    cfd = cfd.loc[:, cfd.nunique() > 1]
    C = (np.column_stack([z(cfd[c]) if c in CONT else cfd[c].to_numpy(float) for c in cfd.columns])
         if cfd.shape[1] else np.zeros((len(dd), 0)))
    idx = pd.Series(np.arange(len(dd)), index=dd.index)
    gi = idx.loc[v.PATNO].to_numpy()
    t = v["t_dx"].to_numpy(float)
    cols = [np.ones(len(v)), t]
    for p in pcols:
        P = z(dd[p])[gi]
        cols += [P, P * t]
    cols += [C[gi], C[gi] * t[:, None]]
    return {"y": v["total"].to_numpy(float), "X": np.column_stack(cols), "g": gi, "t": t,
            "n_donors": int(len(dd)), "n_obs": int(len(v)), "ids": list(dd.index)}


def test(dz, col=3):
    fit = lmm_fit_fallback(dz["y"], dz["X"], dz["g"], dz["t"])
    L = np.zeros(dz["X"].shape[1]); L[col] = 1
    s = satterthwaite(fit, L)
    s.update(tost_partial_r(s["t"], s["df"], EQ_BOUND))
    s.update({"n_donors": dz["n_donors"], "n_obs": dz["n_obs"], "re": fit["re"]})
    return s


def short(s):
    return {k: s[k] for k in ("estimate", "se", "df", "p", "r", "ci90", "n_donors", "n_obs", "re", "error") if k in s}


def q(x):
    x = pd.Series(x, dtype=float).dropna()
    return {"median": float(x.median()), "q25": float(x.quantile(.25)), "q75": float(x.quantile(.75)), "n": int(len(x))}


def ms(x):
    x = pd.Series(x, dtype=float).dropna()
    return {"mean": float(x.mean()), "sd": float(x.std(ddof=1)), "n": int(len(x))}


def merged_categories(values, min_n=MIN_CELL):
    """Integer categories merged with neighbours until each has >= min_n donors."""
    vc = pd.Series(values).dropna().astype(int).value_counts().sort_index()
    groups, cur, n = [], [], 0
    for k, c in vc.items():
        cur.append(int(k)); n += int(c)
        if n >= min_n:
            groups.append((cur, n)); cur, n = [], 0
    if cur:
        if groups:
            last, ln = groups.pop(); groups.append((last + cur, ln + n))
        else:
            groups.append((cur, n))
    if any(n < min_n for _, n in groups):
        return {"suppressed": f"fewer than {min_n} donors in total"}
    lab = lambda ks: str(ks[0]) if len(ks) == 1 else f"{ks[0]}-{ks[-1]}"
    return {lab(ks): n for ks, n in groups}


# ---------------------------------------------------------------- 1, 2 flow and baseline
def per_donor_off(off, ids):
    v = off[off.PATNO.isin(ids)].dropna(subset=["total", "t_dx"]).sort_values("t_dx")
    g = v.groupby("PATNO")
    return pd.DataFrame({"n": g.size(), "span": g.t_dx.max() - g.t_dx.min(), "t_first": g.t_dx.first(),
                         "updrs3_first": g.total.first(), "ledd_first": g.ledd.first() if "ledd" in v else np.nan})


def flow(d_all, d_a03, d, clin, off):
    pdo = per_donor_off(off, d.index)
    dat = clin["datscan"]; ds = dat[dat.PATNO.isin(d.index)].groupby("PATNO").size()
    on = clin["updrs3"][(clin["updrs3"].state == "ON") & clin["updrs3"].PATNO.isin(d.index)]
    return {"n_pd_with_scrna": int(len(d_all)), "n_after_A0_3": int(len(d_a03)), "n_after_G_cells": int(len(d)),
            "n_missing_covariate": int(d[COVS].isna().any(axis=1).sum()),
            "donors_ge1_off_visit": int((pdo.n >= 1).sum()), "donors_ge3_off_visits": int((pdo.n >= 3).sum()),
            "donors_meeting_A0_1": int(((pdo.n >= 3) & (pdo.span >= 2)).sum()),
            "off_visits_total": int(pdo.n.sum()), "on_visits_not_used": int(len(on)),
            "off_visits_per_donor": q(pdo.n), "follow_up_span_y": q(pdo.span),
            "years_since_dx_at_first_off_visit": q(pdo.t_first),
            "sbr_donors_ge1_scan": int((ds >= 1).sum()), "sbr_donors_ge2_scans": int((ds >= 2).sum()),
            "sbr_scans_total": int(ds.sum()),
            "saa_available": int(d.saa_pos.notna().sum()), "nsd_iss_available": int(d.nsd_iss.notna().sum())}


def baseline(d, off):
    pdo = per_donor_off(off, d.index).reindex(d.index)
    return {"n": int(len(d)), "age_onset_y": ms(d.age_onset), "female_n": int(d.sex_female.sum()),
            "genetic_pd_n": int(d.genetic_pd.sum()), "dur_baseline_y": ms(d.dur_baseline), "prs": ms(d.prs),
            "medium_e6_n": int(d.media_e6.sum()),
            "first_off_updrs3": ms(pdo.updrs3_first), "years_since_dx_at_first_off_visit": ms(pdo.t_first),
            "ledd_at_first_off_visit": q(pdo.ledd_first), "ledd_zero_or_missing_at_first_off_visit_n": int((pdo.ledd_first.fillna(0) == 0).sum()),
            "saa_positive_n": int((d.saa_pos == 1).sum()), "saa_negative_n": int((d.saa_pos == 0).sum()),
            "nsd_iss_stage_merged": merged_categories(d.nsd_iss)}


# ---------------------------------------------------------------- 3 OFF composition
def off_composition(ppmi_dir, d, off):
    from ppmi_load import load_colmap, _read
    cm = load_colmap(); s = cm["tables"]["updrs3"]
    u3 = _read(ppmi_dir, s, set(map(str, d.index)), cm)
    tr = pd.to_numeric(u3[s["treated"]], errors="coerce")
    st = u3[s["state"]].astype(str).str.upper().str.strip()
    u3["untreated"] = (tr == 0)
    u3["treated_off"] = (tr != 0) & (st == "OFF")
    u3["event"] = u3[s["event"]].astype(str)
    g = u3.groupby(["PATNO", "date", "event"], as_index=False)[["untreated", "treated_off"]].max()
    v = off[off.PATNO.isin(d.index)].merge(g, on=["PATNO", "date", "event"], how="left")
    v[["untreated", "treated_off"]] = v[["untreated", "treated_off"]].fillna(False).astype(bool)
    cat = np.where(v.untreated & ~v.treated_off, "untreated",
                   np.where(v.treated_off & ~v.untreated, "treated_off", np.where(v.untreated & v.treated_off, "both", "unmatched")))
    v["cat"] = cat
    per = v.groupby("PATNO").cat.agg(lambda c: "all_untreated" if (c == "untreated").all()
                                     else ("all_treated_off" if (c == "treated_off").all() else "mixed"))
    bins = pd.cut(v.t_dx, [-np.inf, 2, 4, np.inf], labels=["<2y", "2-4y", ">=4y"])
    by_time = {str(b): {k: int(n) for k, n in grp.cat.value_counts().items()} for b, grp in v.groupby(bins, observed=True)}
    unt = off.merge(g, on=["PATNO", "date", "event"], how="left")
    unt[["untreated", "treated_off"]] = unt[["untreated", "treated_off"]].fillna(False).astype(bool)
    unt = unt[unt.untreated & ~unt.treated_off]
    return {"visits_by_category": {k: int(n) for k, n in pd.Series(cat).value_counts().items()},
            "donors_by_composition": {k: int(n) for k, n in per.value_counts().items()},
            "visits_by_years_since_dx": by_time,
            "primary_untreated_visits_only": short(test(design(d, unt, ["D2"], COVS)))}


# ---------------------------------------------------------------- 5 batch overlap
def batch_overlap(d):
    dd = d.copy()
    dd["grp"] = dd.batch.map(lambda b: GROUP.get(int(b)) if pd.notna(b) else None)
    dd["D2z"] = z(dd.D2)
    out = {"groups": {}, "r2_batch": {}}
    for k, g in dd.groupby("grp"):
        if len(g) < MIN_CELL:
            raise SystemExit("a batch group has fewer than 5 donors; stopping")
        rest = dd[dd.grp != k]
        lo, hi = np.percentile(rest.D2z, [5, 95])
        smd = {c: float((g[c].mean() - rest[c].mean()) / dd[c].std(ddof=1))
               for c in ("age_onset", "dur_baseline", "prs", "sex_female", "genetic_pd", "D2z")}
        out["groups"][k] = {"n": int(len(g)), "genetic_pd_n": int(g.genetic_pd.sum()), "female_n": int(g.sex_female.sum()),
                            "medium_e6_n": int(g.media_e6.sum()),
                            "share_D2_inside_central90_of_other_groups": float(((g.D2z >= lo) & (g.D2z <= hi)).mean()),
                            "smd_vs_other_groups": smd}
    for c in ("D2z", "age_onset", "dur_baseline", "prs", "sex_female", "genetic_pd"):
        x = dd[[c, "batch"]].dropna()
        tot = ((x[c] - x[c].mean()) ** 2).sum()
        btw = x.groupby("batch")[c].apply(lambda s: len(s) * (s.mean() - x[c].mean()) ** 2).sum()
        out["r2_batch"][c] = float(btw / tot) if tot > 0 else None
    return out


# ---------------------------------------------------------------- 9 stratified bootstrap
def boot_strat(d, off, use_batch, reps, rng, full):
    dz = design(d, off, ["D2"], COVS, use_batch=use_batch)
    ids = np.array(dz["ids"])
    batch = d.loc[ids, "batch"].to_numpy()
    blocks = [np.flatnonzero(dz["g"] == i) for i in range(len(ids))]
    est = []
    for r in range(reps):
        pick = np.concatenate([rng.choice(np.flatnonzero(batch == b), (batch == b).sum(), replace=True) for b in np.unique(batch)])
        rows = [blocks[i] for i in pick]
        gnew = np.concatenate([np.full(len(b), k) for k, b in enumerate(rows)])
        rr = np.concatenate(rows)
        X = dz["X"][rr]
        if np.linalg.matrix_rank(X) < X.shape[1]:
            continue
        f = lmm_fit_fallback(dz["y"][rr], X, gnew, dz["t"][rr])
        est.append(float(f["beta"][3]))
        if (r + 1) % 50 == 0:
            progress(f"  bootstrap {r + 1}/{reps}")
    est = np.array(est)
    return {"reps_used": int(len(est)), "boot_se": float(est.std(ddof=1)),
            "ci95_percentile": [float(x) for x in np.percentile(est, [2.5, 97.5])],
            "share_same_sign": float(np.mean(np.sign(est) == np.sign(full["estimate"]))), "model_se": full["se"]}


# ---------------------------------------------------------------- main analysis
def analyse(d_all, d_a03, d, clin, ppmi_dir, reps, committed):
    rng = np.random.default_rng(SEED)
    off = clin["updrs3"][clin["updrs3"].state == "OFF"]
    dat = clin["datscan"]
    res = {"label": "EXPLORATORY, POST HOC (review 4); aggregates only", "version": VERSION, "seed": SEED,
           "batch_groups_published": "batches 1 and 2 pooled"}
    progress("0 refit check")
    prim = test(design(d, off, ["D2"], COVS))
    s4 = test(design(d, off, ["D2"], COVS, use_batch=True))
    if abs(prim["estimate"] - committed) > 1e-6:
        raise SystemExit("primary beta3 differs from the committed result; stopping")
    res["refit"] = {"primary": short(prim), "S4_batch": short(s4)}

    progress("1-2 flow and baseline")
    res["flow"] = flow(d_all, d_a03, d, clin, off)
    res["baseline"] = baseline(d, off)
    progress("3 OFF composition")
    res["off_state"] = off_composition(ppmi_dir, d, off)
    progress("4 NSD-ISS")
    dd = d.copy()
    med = dd.nsd_iss.median()
    dd["nsd_high"] = (dd.nsd_iss > med).astype(float).where(dd.nsd_iss.notna())
    res["nsd_iss"] = {"stage_merged": merged_categories(d.nsd_iss), "median_stage": float(med),
                      "H3_D2_dichotomised_above_median": short(fit_cross(dd, "D2", "nsd_high", COVS)),
                      "n_above_median": int((dd.nsd_high == 1).sum()), "n_at_or_below": int((dd.nsd_high == 0).sum())}
    progress("5 batch overlap")
    res["batch_overlap"] = batch_overlap(d)

    progress("6 within-batch centring")
    dw = d.copy()
    bm = dw.groupby("batch").D2.transform("mean")
    dw["D2_within"], dw["D2_between"] = dw.D2 - bm, bm
    res["within_batch"] = {
        "a_within_registered_covs": short(test(design(dw, off, ["D2_within"], COVS))),
        "b_within_plus_batch_dummies": short(test(design(dw, off, ["D2_within"], COVS, use_batch=True))),
        "c_within_and_between": {"within": short(test(design(dw, off, ["D2_within", "D2_between"], COVS), col=3)),
                                 "between": short(test(design(dw, off, ["D2_within", "D2_between"], COVS), col=5))}}

    progress("7 A0-1 donors only")
    pdo = per_donor_off(off, d.index)
    keep = pdo.index[(pdo.n >= 3) & (pdo.span >= 2)]
    d44 = d.loc[d.index.intersection(keep)]
    res["a01_donors_only"] = {"n": int(len(d44)), "primary": short(test(design(d44, off, ["D2"], COVS))),
                              "S4_batch": short(test(design(d44, off, ["D2"], COVS, use_batch=True)))}

    progress("8 SBR with repeated scans")
    sbr = {"registration_II": {}, "registration_1": {}}
    for k in ("D2", "D4"):
        sbr["registration_II"][k] = {"ge1_scan_registered": short(fit_long(d, dat, k, COVS)),
                                     "ge2_scans": short(fit_long(d, dat, k, COVS, min_visits=2))}
    for k in ("P2", "P3", "P4"):
        sbr["registration_1"][k] = {"ge1_scan_registered": short(fit_long(d_a03, dat, k, COVS)),
                                    "ge2_scans": short(fit_long(d_a03, dat, k, COVS, min_visits=2))}
    res["sbr_repeat"] = sbr

    progress(f"9 stratified bootstrap ({reps} reps x 2; slow)")
    t0 = time.time()
    res["boot_strat"] = {"primary": boot_strat(d, off, False, reps, rng, prim),
                         "S4_batch": boot_strat(d, off, True, reps, rng, s4), "seconds": round(time.time() - t0)}

    thr = OUT / "d2_thresholds.csv"
    if thr.exists():
        progress("10 DA-label threshold sweep")
        T = pd.read_csv(thr)
        sw = {}
        for t, g in T.groupby("t"):
            g = g.set_index("run")
            dt = d.copy()
            dt["D2_t"] = dt["run"].map(g.D2)
            dt["n_da_t"] = dt["run"].map(g.n_da)
            sw[f"{t:.3f}"] = {"same_donors": short(test(design(dt, off, ["D2_t"], COVS))),
                              "g_cells_at_t": short(test(design(dt[dt.n_da_t >= MIN_DA], off, ["D2_t"], COVS)))}
        res["thresholds"] = sw
    else:
        res["thresholds"] = "not run: data/derived/review4/d2_thresholds.csv missing (run review4_cell.py --step thresholds first)"
    return res


def no_ids(obj, ids):
    text = json.dumps(obj)
    bad = [i for i in ids if f'"{i}"' in text]
    if bad or "PPMI" in text:
        raise SystemExit("a donor identifier was found in the output; nothing written")


def main(argv=None):
    from ppmi_load import build
    from scrn_gate import read_table
    ap = argparse.ArgumentParser()
    ap.add_argument("--s1", required=True)
    ap.add_argument("--ppmi-dir", required=True)
    ap.add_argument("--reps", type=int, default=500)
    a = ap.parse_args(argv)
    lines, _ = assemble(ROOT / "data/derived/phenotypes", ROOT / "data/derived/phenotypes_da")
    gates = json.load(open(ROOT / "data/derived/phenotypes/gates_prelink.json"))
    s1 = read_table(Path(a.s1))
    d0 = donor_table(lines, s1, pd.DataFrame(columns=["PATNO", "sex_female", "age_onset", "dur_baseline", "saa_pos", "nsd_iss"]))
    clin = build(a.ppmi_dir, list(d0.index))
    d_all = donor_table(lines, s1, clin["donors"])
    d_a03 = d_all[d_all.n_cells_qc >= gates["A0_3"]["min_qc_cells"]]
    d = d_a03[d_a03.n_da_v2 >= MIN_DA]
    committed = json.load(open(ROOT / "results" / "c2c2_models_da.json"))["H1_DA_primary"]["estimate"]
    res = analyse(d_all, d_a03, d, clin, a.ppmi_dir, a.reps, committed)
    res["git_commit"] = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    res = _clean(res)
    no_ids(res, [str(i) for i in d_all.index])
    OUT.mkdir(parents=True, exist_ok=True)
    for p in (OUT / "review4_clinical.json", RES):
        json.dump(res, open(p, "w"), indent=1)
    print("written", OUT / "review4_clinical.json", "and", RES.relative_to(ROOT), "(aggregates only)")


if __name__ == "__main__":
    main()
