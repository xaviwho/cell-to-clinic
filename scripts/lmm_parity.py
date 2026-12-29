"""Parity of the custom REML LMM and Satterthwaite df (scripts/lmm.py) against reference results.
Review 4 (2026-12-29). SYNTHETIC DATA ONLY; no participant-level data and no data/ access.

R/lme4/lmerTest is not installed here, so two references are used:
  1. statsmodels MixedLM (REML, random intercept and slope, unstructured covariance): fixed effects,
     their SEs and the REML log-likelihood at the optimum, on designs like the linkage model
     (47 donors, about 11 irregular visits, 16 fixed effects: intercept, t, P, P x t, 6 covariates and
     their interactions with t).
  2. A closed form for Satterthwaite df: with balanced, complete visits (every donor at the same
     times), the df of a slope-level donor contrast such as P x t equals n_donors minus the number of
     slope-level fixed effects (here 47 - 8 = 39), as in lmerTest. statsmodels has no Satterthwaite df.
Writes results/c2c_lmm_parity.json and paper/generated/c2c_parity_numbers.tex.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from lmm import lmm_fit, satterthwaite  # noqa: E402
from statsmodels.regression.mixed_linear_model import MixedLM  # noqa: E402

SEED, N, NCOV = 20261231, 47, 6
REPS_A, REPS_B = 20, 10


def design(rng, balanced):
    P = rng.normal(0, 1, N)
    C = np.column_stack([rng.normal(0, 1, N) for _ in range(4)] + [rng.integers(0, 2, N) for _ in range(2)]).astype(float)
    rows = []
    for i in range(N):
        tt = np.arange(0, 6.0, 0.5)[:11] if balanced else np.sort(np.r_[0.0, rng.uniform(0, 6, 3 + rng.poisson(8) - 1)])
        rows += [(i, x) for x in tt]
    g = np.array([r[0] for r in rows]); t = np.array([r[1] for r in rows])
    Pv, Cv = P[g], C[g]
    X = np.column_stack([np.ones(len(t)), t, Pv, Pv * t, Cv, Cv * t[:, None]])
    b = np.r_[20.0, 2.5, 0.5, -0.4, rng.normal(0, 0.3, 2 * NCOV)]
    u0 = rng.normal(0, 6, N); u1 = 0.3 * u0 / 6 * 1.5 + rng.normal(0, 1.5 * np.sqrt(1 - 0.09), N)
    y = X @ b + u0[g] + u1[g] * t + rng.normal(0, 4.5, len(t))
    return y, X, g, t


def sm_fit(y, X, g, t):
    Z = np.column_stack([np.ones(len(t)), t])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = MixedLM(y, X, groups=g, exog_re=Z)
        best = None
        for meth in ("lbfgs", "bfgs", "powell"):
            try:
                r = m.fit(reml=True, method=meth, maxiter=5000)
            except Exception:
                continue
            if best is None or r.llf > best.llf:
                best = r
    return best


def main():
    rng = np.random.default_rng(SEED)
    A = []
    for _ in range(REPS_A):
        y, X, g, t = design(rng, balanced=False)
        f = lmm_fit(y, X, g, t, "slope_corr")
        s = satterthwaite(f, np.eye(X.shape[1])[3])
        r = sm_fit(y, X, g, t)
        fe = np.asarray(r.fe_params); se = np.asarray(r.bse_fe)
        ours_se = np.sqrt(np.diag(f["cov_beta"]))
        A.append({"converged": f["converged"], "max_abs_diff_beta_over_se": float(np.max(np.abs(f["beta"] - fe) / se)),
                  "beta3_ours": float(f["beta"][3]), "beta3_sm": float(fe[3]),
                  "se3_ours": s["se"], "se3_sm": float(se[3]), "se3_ratio": s["se"] / float(se[3]),
                  "max_se_ratio_dev": float(np.max(np.abs(ours_se / se - 1))),
                  "reml_llf_ours": float(-f["reml_dev"] / 2), "reml_llf_sm": float(r.llf)})
    B = []
    for _ in range(REPS_B):
        y, X, g, t = design(rng, balanced=True)
        f = lmm_fit(y, X, g, t, "slope_corr")
        s = satterthwaite(f, np.eye(X.shape[1])[3])
        B.append({"converged": f["converged"], "df": s["df"], "df_method": s["df_method"]})
    df_exact = N - (2 + NCOV)
    out = {"label": "synthetic data only; parity check of scripts/lmm.py", "seed": SEED,
           "A_vs_statsmodels": {"reps": REPS_A,
                                "all_converged": all(a["converged"] for a in A),
                                "max_abs_beta_diff_in_se": max(a["max_abs_diff_beta_over_se"] for a in A),
                                "max_rel_se_diff": max(a["max_se_ratio_dev"] for a in A),
                                "beta3_max_abs_diff": max(abs(a["beta3_ours"] - a["beta3_sm"]) for a in A),
                                "llf_max_abs_diff": max(abs(a["reml_llf_ours"] - a["reml_llf_sm"]) for a in A),
                                "llf_ours_minus_sm_min": min(a["reml_llf_ours"] - a["reml_llf_sm"] for a in A),
                                "fits": A},
           "B_satterthwaite_balanced": {"reps": REPS_B, "df_exact": df_exact,
                                        "df_min": min(b["df"] for b in B), "df_max": max(b["df"] for b in B),
                                        "all_satterthwaite": all(b["df_method"] == "satterthwaite" for b in B),
                                        "fits": B}}
    json.dump(out, open(ROOT / "results" / "c2c_lmm_parity.json", "w"), indent=1)
    a, b = out["A_vs_statsmodels"], out["B_satterthwaite_balanced"]
    mac = {"ccparReps": REPS_A, "ccparBeta": f"{a['max_abs_beta_diff_in_se']:.4f}",
           "ccparSE": f"{100 * a['max_rel_se_diff']:.1f}", "ccparLlf": f"{a['llf_max_abs_diff']:.4f}",
           "ccparDfExact": df_exact, "ccparDfLo": f"{b['df_min']:.3f}", "ccparDfHi": f"{b['df_max']:.3f}"}
    (ROOT / "paper" / "generated" / "c2c_parity_numbers.tex").write_text(
        "% AUTO-GENERATED by scripts/lmm_parity.py (synthetic data) -- do not edit by hand.\n"
        + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in mac.items()), encoding="utf-8")
    print({k: v for k, v in a.items() if k != "fits"})
    print({k: v for k, v in b.items() if k != "fits"})


if __name__ == "__main__":
    main()
