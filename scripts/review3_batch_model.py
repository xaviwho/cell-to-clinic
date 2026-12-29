"""EXPLORATORY, POST HOC (review3-v1.0.0). Requested in the third mock review (2026-12-29).
RUN BY THE USER in their own terminal; Claude reads only the aggregate output. Aggregates only.

Sample and model are exactly those of the registered primary H1-DA (scripts/models_da.py): the 47 PD
donors after A0-3 and G-cells, OFF-state MDS-UPDRS III, >= 3 OFF visits, D2 (SNCA in DA neurons),
REML LMM with correlated random intercept + slope and the registered fallbacks, Satterthwaite df,
covariates COVS and their x time terms (scripts/models.py, unchanged). Nothing here replaces the
registered analysis; every result is labelled post hoc in the paper.

  1  Batch structure: donors per batch; per batch mean/SD of D2 (z over the 47), of the per-donor OLS
     UPDRS III slope (donors with >= 3 OFF visits), and of each covariate; visits and follow-up span.
  2  Leave-one-batch-out: beta3 of the registered model (media covariate) and of the batch-dummy model
     (registered sensitivity S4) with each batch removed in turn.
  3  Specification and diagnostics of the primary and S4 fits: fixed-effect columns, random-effect
     structure, fallback log, random-effect SDs/correlation, conditional-residual and BLUP summaries
     (skewness, excess kurtosis, Shapiro-Wilk p, share |standardised residual| > 3), a quadratic-time
     check (t^2 and P x t^2 added; their p and the change in beta3), and donor influence
     (|delta beta3| / SE per left-out donor: max, and counts > 0.5 and > 1).
  4  Parsimonious covariates: beta3 with (a) no covariates, (b) age at onset and disease duration at
     baseline only (the two clinical covariates with the strongest prior link to motor progression),
     (c) as (b) plus batch dummies; the registered model is listed for reference.
  5  Inference checks on the observed design (visit times, covariates and D2 of the 47 donors):
     5a parametric simulation under the fitted null (beta3 = 0, other parameters at their fitted
        values): type-I error at 0.05 and uniformity of p (KS);
     5b parametric simulation at the fitted beta3: coverage of the 95% CI;
     5c donor-level (cluster) bootstrap of beta3: percentile 95% CI and bootstrap SE;
     each for the primary and the S4 model. Default 500 replicates each (--reps).

Output: data/derived/review3_batch_model.json and results/c2c2_review3.json (identical; aggregates only;
the script stops if any donor ID appears in the output).
Usage (same inputs as scripts/explore_batch.py):
  python scripts/review3_batch_model.py --s1 <FOUNDIN sample table> --ppmi-dir <PPMI folder> [--reps 500]
"""
from __future__ import annotations

import argparse, json, subprocess, sys, time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmm import lmm_fit_fallback, satterthwaite, tost_partial_r  # noqa: E402
from models import (COVS, CONT, A01_MIN_VISITS, EQ_BOUND, donor_table, covariate_frame, fit_long, z,  # noqa: E402
                    _clean)
from models_da import assemble, MIN_DA  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
VERSION = "1.0.0"
SEED = 20261230
PARSIMONIOUS = ["age_onset", "dur_baseline"]


# ---------------------------------------------------------------- design (mirrors models.fit_long)
def design(d, off, pcol, covs, use_batch=False, extra_time_terms=False):
    """Same construction as models.fit_long; returns the arrays instead of only the test."""
    cf = covariate_frame(d, covs, use_batch)
    ok = d[pcol].notna() & cf.notna().all(1)
    v = off[off.PATNO.isin(d.index[ok])].dropna(subset=["total", "t_dx"])
    cnt = v.groupby("PATNO").size()
    keep = cnt.index[cnt >= A01_MIN_VISITS]
    v = v[v.PATNO.isin(keep)]
    dd = d.loc[keep]
    cfd = covariate_frame(dd, covs, use_batch)
    cfd = cfd.loc[:, cfd.nunique() > 1]
    P = z(dd[pcol])
    C = (np.column_stack([z(cfd[c]) if c in CONT else cfd[c].to_numpy(float) for c in cfd.columns])
         if cfd.shape[1] else np.zeros((len(dd), 0)))
    idx = pd.Series(np.arange(len(dd)), index=dd.index)
    gi = idx.loc[v.PATNO].to_numpy()
    t = v["t_dx"].to_numpy(float)
    Pv, Cv = P[gi], C[gi]
    cols = [np.ones(len(v)), t, Pv, Pv * t, Cv, Cv * t[:, None]]
    names = ["intercept", "time", "P", "P:time"] + list(cfd.columns) + [f"{c}:time" for c in cfd.columns]
    if extra_time_terms:
        cols += [t ** 2, Pv * t ** 2]
        names += ["time^2", "P:time^2"]
    X = np.column_stack(cols)
    return {"y": v["total"].to_numpy(float), "X": X, "g": gi, "t": t, "names": names,
            "n_donors": int(len(dd)), "ids": list(dd.index), "covariates": list(cfd.columns)}


def test(dz, col=3):
    fit = lmm_fit_fallback(dz["y"], dz["X"], dz["g"], dz["t"])
    L = np.zeros(dz["X"].shape[1]); L[col] = 1
    s = satterthwaite(fit, L)
    s.update(tost_partial_r(s["t"], s["df"], EQ_BOUND))
    s.update({"n_donors": dz["n_donors"], "n_obs": int(len(dz["y"])), "re": fit["re"], "fallback_log": fit["fallback_log"]})
    return s, fit


def short(s):
    return {k: s[k] for k in ("estimate", "se", "df", "p", "r", "ci90", "n_donors", "n_obs", "re") if k in s}


# ---------------------------------------------------------------- 1 batch structure
def per_donor_slopes(off, ids):
    out, span, nvis = {}, {}, {}
    for pid, v in off[off.PATNO.isin(ids)].dropna(subset=["total", "t_dx"]).groupby("PATNO"):
        if len(v) >= A01_MIN_VISITS and v.t_dx.nunique() > 1:
            out[pid] = np.polyfit(v.t_dx, v.total, 1)[0]
            span[pid] = v.t_dx.max() - v.t_dx.min()
            nvis[pid] = len(v)
    return pd.Series(out), pd.Series(span), pd.Series(nvis)


def batch_structure(d, off):
    dd = d.copy()
    dd["D2z"] = z(dd["D2"])
    s, span, nv = per_donor_slopes(off, dd.index)
    dd = dd.assign(slope=s, span=span, n_visits=nv)
    summ = lambda x: {"mean": float(np.nanmean(x)), "sd": float(np.nanstd(x, ddof=1)) if np.sum(~np.isnan(x)) > 1 else None}
    out = {}
    for b, g in dd.groupby("batch"):
        out[str(int(b))] = {
            "n_donors": int(len(g)), "D2_z": summ(g.D2z.to_numpy(float)), "slope_updrs3_per_y": summ(g.slope.to_numpy(float)),
            "age_onset": summ(g.age_onset.to_numpy(float)), "dur_baseline": summ(g.dur_baseline.to_numpy(float)),
            "prs": summ(g.prs.to_numpy(float)), "share_female": float(g.sex_female.mean()),
            "share_genetic_pd": float(g.genetic_pd.mean()), "media_e6": float(g.media_e6.mean()),
            "off_visits": summ(g.n_visits.to_numpy(float)), "follow_up_span_y": summ(g.span.to_numpy(float)),
        }
    return out


# ---------------------------------------------------------------- 3 diagnostics
def diagnostics(fit, dz):
    d = fit["_d"]
    beta, D, sigma = fit["beta"], fit["re_cov"], fit["sigma"]
    res, blups = [], []
    for y, X, Z in d.blocks:
        V = Z @ D @ Z.T + sigma ** 2 * np.eye(len(y))
        e = y - X @ beta
        b = D @ Z.T @ np.linalg.solve(V, e)
        blups.append(b)
        res.append(e - Z @ b)
    r = np.concatenate(res) / sigma
    B = np.vstack(blups)

    def shape(x):
        x = np.asarray(x, float)
        return {"skew": float(stats.skew(x)), "excess_kurtosis": float(stats.kurtosis(x)),
                "shapiro_p": float(stats.shapiro(x).pvalue) if 3 <= len(x) <= 5000 else None}

    out = {"fixed_effects": dz["names"], "n_fixed": len(dz["names"]), "random_effects": fit["re"],
           "fallback_log": fit["fallback_log"], "sigma_resid": float(sigma),
           "re_sd": [float(v) for v in np.sqrt(np.diag(D))], "re_corr": float(fit["re_corr"]),
           "resid_std": {**shape(r), "share_abs_gt3": float(np.mean(np.abs(r) > 3))},
           "blup_intercept": shape(B[:, 0])}
    if B.shape[1] > 1:
        out["blup_slope"] = shape(B[:, 1])
    return out


def influence(d, off, covs, use_batch, full):
    ids = design(d, off, "D2", covs, use_batch)["ids"]
    delta = []
    for i in ids:
        s, _ = test(design(d.drop(index=i), off, "D2", covs, use_batch))
        delta.append(abs(s["estimate"] - full["estimate"]) / full["se"])
    delta = np.array(delta)
    return {"max_abs_delta_beta3_se_units": float(delta.max()), "n_gt_0_5": int((delta > 0.5).sum()),
            "n_gt_1": int((delta > 1).sum()), "n_donors": int(len(delta))}


# ---------------------------------------------------------------- 5 inference checks
def simulate_y(fit, X, g, t, beta, rng):
    D, sigma = fit["re_cov"], fit["sigma"]
    ng = g.max() + 1
    b = rng.multivariate_normal(np.zeros(D.shape[0]), D, size=ng) if D.shape[0] > 1 else rng.normal(0, np.sqrt(D[0, 0]), (ng, 1))
    Zb = b[g, 0] + (b[g, 1] * t if D.shape[0] > 1 else 0.0)
    return X @ beta + Zb + rng.normal(0, sigma, len(t))


def inference_checks(dz, fit, full, reps, rng):
    X, g, t = dz["X"], dz["g"], dz["t"]
    out = {}
    # 5a null
    b0 = fit["beta"].copy(); b0[3] = 0.0
    p0, fb0 = [], 0
    for _ in range(reps):
        s, f = test({**dz, "y": simulate_y(fit, X, g, t, b0, rng)})
        p0.append(s["p"]); fb0 += f["re"] != "slope_corr"
    p0 = np.array(p0)
    rate = float(np.mean(p0 < 0.05))
    out["null"] = {"reps": reps, "type1_at_05": rate, "mc_se": float(np.sqrt(rate * (1 - rate) / reps)),
                   "ks_uniform_p": float(stats.kstest(p0, "uniform").pvalue), "share_fallback": fb0 / reps}
    # 5b coverage at the fitted beta3
    cover, fb1 = 0, 0
    for _ in range(reps):
        s, f = test({**dz, "y": simulate_y(fit, X, g, t, fit["beta"], rng)})
        half = stats.t.ppf(0.975, s["df"]) * s["se"]
        cover += (s["estimate"] - half <= fit["beta"][3] <= s["estimate"] + half)
        fb1 += f["re"] != "slope_corr"
    out["alt_coverage95"] = {"reps": reps, "coverage": cover / reps, "share_fallback": fb1 / reps}
    # 5c donor-level bootstrap
    blocks = [np.flatnonzero(g == k) for k in range(g.max() + 1)]
    est = []
    for _ in range(reps):
        pick = rng.integers(0, len(blocks), len(blocks))
        rows = np.concatenate([blocks[k] for k in pick])
        newg = np.concatenate([np.full(len(blocks[k]), j) for j, k in enumerate(pick)])
        try:
            s, _ = test({**dz, "y": dz["y"][rows], "X": X[rows], "g": newg, "t": t[rows]})
            est.append(s["estimate"])
        except (np.linalg.LinAlgError, ValueError):
            continue
    est = np.array(est)
    out["donor_bootstrap"] = {"reps_ok": int(len(est)), "reps": reps, "se_boot": float(est.std(ddof=1)),
                              "se_model": float(full["se"]), "ci95_percentile": [float(np.percentile(est, 2.5)), float(np.percentile(est, 97.5))],
                              "share_same_sign": float(np.mean(np.sign(est) == np.sign(full["estimate"])))}
    return out


# ---------------------------------------------------------------- main analysis
def analyse(d, off, reps, committed=None, progress=print):
    rng = np.random.default_rng(SEED)
    res = {"version": VERSION, "label": "EXPLORATORY, POST HOC (review 3); aggregates only", "seed": SEED}
    progress("1 batch structure")
    res["batch_structure"] = batch_structure(d, off)

    progress("primary and S4 refits")
    dz_p, dz_b = design(d, off, "D2", COVS), design(d, off, "D2", COVS, use_batch=True)
    prim, fit_p = test(dz_p)
    s4, fit_b = test(dz_b)
    check = fit_long(d, off, "D2", COVS, min_visits=A01_MIN_VISITS)
    if abs(check["estimate"] - prim["estimate"]) > 1e-8:
        raise SystemExit("design() does not reproduce models.fit_long; stopping")
    if committed is not None and abs(committed - prim["estimate"]) > 1e-6:
        raise SystemExit("primary beta3 differs from the committed result; stopping")
    res["refit"] = {"primary": short(prim), "S4_batch": short(s4)}

    progress("2 leave-one-batch-out")
    lobo = {}
    for b in sorted(d.batch.dropna().unique()):
        sub = d[d.batch != b]
        lobo[str(int(b))] = {"primary": short(test(design(sub, off, "D2", COVS))[0]),
                             "S4_batch": short(test(design(sub, off, "D2", COVS, use_batch=True))[0])}
    res["leave_one_batch_out"] = lobo

    progress("3 diagnostics")
    diag = {}
    for name, fit, dz, ub, full in (("primary", fit_p, dz_p, False, prim), ("S4_batch", fit_b, dz_b, True, s4)):
        q, _ = test(design(d, off, "D2", COVS, ub, extra_time_terms=True))
        dzq = design(d, off, "D2", COVS, ub, extra_time_terms=True)
        k_t2, k_pt2 = dzq["names"].index("time^2"), dzq["names"].index("P:time^2")
        st2, _ = test(dzq, k_t2)
        spt2, _ = test(dzq, k_pt2)
        diag[name] = {**diagnostics(fit, dz),
                      "quadratic_time": {"p_time2": st2["p"], "p_P_time2": spt2["p"], "beta3_with_quadratic": q["estimate"],
                                         "beta3_change_se_units": float((q["estimate"] - full["estimate"]) / full["se"])},
                      "influence": influence(d, off, COVS, ub, full)}
    res["diagnostics"] = diag

    progress("4 parsimonious covariates")
    res["covariate_sensitivity"] = {
        "registered": short(prim),
        "a_no_covariates": short(test(design(d, off, "D2", []))[0]),
        "b_onset_duration": short(test(design(d, off, "D2", PARSIMONIOUS))[0]),
        "c_onset_duration_batch": short(test(design(d, off, "D2", PARSIMONIOUS, use_batch=True))[0]),
    }

    progress(f"5 inference checks ({reps} replicates x 3 x 2 models; slow)")
    t0 = time.time()
    res["inference_checks"] = {"primary": inference_checks(dz_p, fit_p, prim, reps, rng),
                               "S4_batch": inference_checks(dz_b, fit_b, s4, reps, rng)}
    res["inference_checks"]["seconds"] = round(time.time() - t0)
    return res


def no_ids(obj, ids):
    text = json.dumps(obj)
    bad = [i for i in ids if f'"{i}"' in text]
    if bad:
        raise SystemExit(f"{len(bad)} donor ID(s) found in the output; nothing written")


def main(argv=None):
    from ppmi_load import build
    from scrn_gate import read_table
    ap = argparse.ArgumentParser()
    ap.add_argument("--s1", required=True)
    ap.add_argument("--ppmi-dir", required=True)
    ap.add_argument("--reps", type=int, default=500)
    ap.add_argument("--out", default=str(ROOT / "data" / "derived" / "review3_batch_model.json"))
    a = ap.parse_args(argv)
    lines, _ = assemble(ROOT / "data/derived/phenotypes", ROOT / "data/derived/phenotypes_da")
    gates = json.load(open(ROOT / "data/derived/phenotypes/gates_prelink.json"))
    s1 = read_table(Path(a.s1))
    d0 = donor_table(lines, s1, pd.DataFrame(columns=["PATNO", "sex_female", "age_onset", "dur_baseline", "saa_pos", "nsd_iss"]))
    clin = build(a.ppmi_dir, list(d0.index))
    d = donor_table(lines, s1, clin["donors"])
    d = d[(d.n_cells_qc >= gates["A0_3"]["min_qc_cells"]) & (d.n_da_v2 >= MIN_DA)]
    committed = json.load(open(ROOT / "results" / "c2c2_models_da.json"))["H1_DA_primary"]["estimate"]
    res = analyse(d, clin["updrs3"][clin["updrs3"].state == "OFF"], a.reps, committed)
    res["git_commit"] = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    res = _clean(res)
    no_ids(res, [str(i) for i in d.index])
    for p in (Path(a.out), ROOT / "results" / "c2c2_review3.json"):
        json.dump(res, open(p, "w"), indent=1)
    print("written", a.out, "and results/c2c2_review3.json (aggregates only)")


if __name__ == "__main__":
    main()
