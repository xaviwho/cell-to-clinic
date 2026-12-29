# Activity log: FOUNDIN-PD cell-to-clinic

Progress record for the FOUNDIN-PD (PPMI Project 150) cell-to-clinic analysis. The newest entry is first.

> **Public repository.** This log holds no participant-level information: no PATNOs, cell-line (CDI) numbers, per-line values, credentials or data. Controlled-access data stays on the local machine under `data/`, which is git-ignored.

> **Two sessions share this log.** The **local session** (Claude in VS Code, on the machine with the data) is the **main environment**: from 2026-11-12 it does all the work, including scripts, analyses, commits and tags. The **planning session** (Claude on claude.ai, no data access) reads this log and can raise requests or reviews. Each entry is tagged with which session wrote it. Requests go under **"For the local session"** / **"For the planning session"** headings. Pull before starting, commit and push when done. Only aggregate, non-identifying results go here.

---

## 2026-12-29 (local session): review 4, part B results into the paper and a Supplementary Material

**EXPLORATORY, POST HOC.** The user ran `review4_cell.py` (steps thresholds, eqtl, a04) and `review4_clinical.py` in their own terminal at tag `review4-v1.0.0` (commit 6d987f0). Claude read only the two aggregate results files. All reproduction checks passed: primary β̂3 −0.566, D2 at t* (max difference 3×10⁻⁷), A0-4 AUC 0.720, D2 ICC 0.83.

- **Public copy:** `scripts/paper_review4.py` replaces every donor count of 1–4 in `results/c2c_review4_clinical.json` with "<5" (5 values). It also withholds the 4 sex and genetic-PD SMDs of batch groups whose count is suppressed. The unsuppressed copy stays local in `data/derived/review4/`.
- **Supplementary Material:** new `paper/supplement.tex`, built as `paper/supplement.pdf` (4 pages, 8 tables, all generated). It is hosted in the repository and not submitted as IEEE supplementary files, which count toward the 14-page limit. Contents:
  - S1 cohort, visits and baseline;
  - S2 OFF-state composition;
  - S3 batch groups;
  - S4 within/between-batch terms, the A0-1 donors and untreated-only refits;
  - S5 batch-stratified bootstrap;
  - S6 DA-label threshold sweep;
  - S7 G-eQTL on the 24 common pairs;
  - S8 A0-4 CV details;
  - S9 NSD-ISS and SBR (uninformative).
- **Main text, a few sentences only:**
  - Results IV-A: stratified-fold AUC 0.71.
  - Results IV-E: separate within- and between-batch terms give within −0.33 (p 0.19) and batch mean −0.86 (p 0.019, five values); all 19 medium-E6 donors are in batches 4–5.
  - Results IV-F: within-batch bootstrap −1.39 to −0.01; thresholds up to t = 0.20 give −0.62 to −0.78; the 44 A0-1 donors give −0.58 (−0.38 with batch dummies); untreated visits alone give r −0.46, p 0.18; a pointer to the supplement.
  - Discussion: the batch mean carries the larger estimate and also rests on five values.
  - Deviations: the analysis history and the post-hoc row list the review-4 checks.
- **Build:** 0 errors, 0 undefined, 0 overfull, **14 pages** (page 14: 48 lines). This includes the user's `\scalebox` on the deviations table. The abstract is unchanged.

---

## 2026-12-29 (local session): review 4, part B scripts written (for the user to run; tag review4-v1.0.0)

**EXPLORATORY, POST HOC.** Claude wrote these scripts but did not run them on any real data, because of the PPMI AI-tools policy. The user runs them, and Claude reads only the aggregate output in `results/`.

- `scripts/review4_cell.py` (no clinical data) has three steps:
  - `thresholds`: DA-label threshold sweep. It recomputes D2 at t* = -0.10 and at stricter thresholds from the stored cell scores, and checks that the value at t* reproduces `lines_da.csv`. It reports the ICC, DA cells per run and G-cells exclusions per threshold. Per-run values stay local in `data/derived/review4/`.
  - `eqtl`: G-eQTL restricted to the pairs testable in all three pseudobulks (kappa, pi1, null, effect-size correlation).
  - `a04`: A0-4 cross-validation details. It reports the per-repeat AUC distribution, skipped folds, low-yield lines per fold, the permutation null 95th percentile and a stratified-fold sensitivity, and checks that the registered AUC reproduces 0.72.
- `scripts/review4_clinical.py` (same inputs as review 3) covers:
  - cohort and visit flow, and a baseline table (NSD-ISS categories merged to at least 5 donors each);
  - OFF visits split into untreated vs treated-but-OFF, plus a primary refit on untreated visits only;
  - NSD-ISS, with a dichotomised H3;
  - batch overlap (groups 1-2/3/4/5; SMDs; R^2 of batch);
  - within-batch-centred D2 (alone, with batch dummies, and within + between together);
  - the 44 A0-1 donors;
  - SBR with at least 2 scans (registration II D2/D4, registration 1 P2-P4);
  - a donor bootstrap stratified by batch;
  - primary refits at each DA threshold.
  - It checks that the refit equals the committed beta3 and stops if any donor ID appears in the output.
- A smoke test of the clinical functions on fake data passed. The cell script could not be tested without the data.

---

## 2026-12-29 (local session): review 4 (three-reviewer report), part A: text, figures, aggregate and synthetic analyses

All of this work uses committed aggregates (`results/`) or synthetic data only. Nothing touched participant-level data.

- **Whole-workflow simulation** (`scripts/sim_workflow.py`, tags `sim-workflow-v1.0.0`; `v1.0.1` changed only the table layout, results identical; synthetic; post hoc):
  - Design: 79 lines in 5 batches of the observed sizes, a 20-gene pathway score with D2's batch share (0.20), about 11 irregular visits per donor (slope reliability 0.60), and a two-stage analysis.
  - Arms: ungated, stability, outcome-free (stability plus a genetic positive control) and full (plus coherence). Classes are reported **among the tests run**, and a test not run counts as an abstention.
  - Results: the outcome-free gates abstain but leave the classes of the tests they admit unchanged. With a true association, an unstable phenotype was classed equivalent in 60% of tests run vs 62% ungated. The earlier claim "the gate reduces false equivalence" held only per study, through abstention, and is corrected.
  - The outcome-dependent coherence gate raised false positives among the tests it admitted: 5% to 9% under the null, and 13% to 20% under batch confounding. Batch dummies brought the ungated rate back to 5%.
  - Output: `results/c2c_sim_workflow.json`. Table IV(b) is replaced.
- **Per-test estimates** (`scripts/test_estimates.py`): beta with 95% CI in outcome units, r with 90% CI to 3 decimals, and an exact TOST p for all 28 rows. Output: `results/c2c_test_estimates.csv/.md`.
  - The TOST call reproduces the registered equivalence call for every tested row (asserted).
  - H4: upper bound 0.3997, p_TOST 0.0498.
- **Figures 2-3:** CI endpoints within 0.005 of ±0.40 are printed to 3-4 decimals. The band is renamed "registered equivalence margin", and labels now read MDS-UPDRS III.
  - `svg2pdf.py` now fails loudly if Edge does not rewrite the PDF. Edge only prints from PowerShell here, not from the sandboxed shell.
- **Fig. 1:** shows the A0-4 verdicts (fail, then partial; the proceeding decision was amended), marks A0-5 as outcome-dependent, and reads "excluded from confirmatory testing; descriptive estimate".
- **Table II:** the caption is qualified, and daggers mark the A0-4 amendment and the outcome-dependent A0-5. **Table V:** rows are chronological, with a stage line under each item.
- **Text:**
  - "within the prespecified ±0.40 margin per test" replaces "equivalent to zero".
  - "t-derived standardised effect size" is used for r, and the TOST p is defined.
  - MDS-UPDRS III is used throughout.
  - H4 is described as a cross-assay check.
  - The abstract and conclusion qualify "thresholds fixed in advance" / "every analysis".
  - 95% CIs are given in outcome units for the primary (-1.10 to -0.03) and for S4 (-0.95 to 0.21).
- **LMM parity** (`scripts/lmm_parity.py`, tag `lmm-parity-v1.0.0`; synthetic). On 20 data sets of the linkage design, `lmm.py` matched statsmodels MixedLM: fixed effects within 0.0003 SE, SEs within 0.4%, equal REML likelihood. On a balanced design the Satterthwaite df for beta3 was 39.000, against the exact 39. R/lme4 is not installed, so lmerTest itself was not compared. Output: `results/c2c_lmm_parity.json`; one sentence added to Methods (Implementation).
- **Not done here (needs the user):** the ethics/consent statement; the user-run analyses (part B).
- **Build:** 0 errors, 0 undefined, 0 overfull. Abstract 249 words. **14 pages.**

---

## 2026-12-29 (local session): Review-3 results written into the paper

- **New generator** `scripts/paper_review3.py` (reads committed `results/` only). It writes `paper/generated/c2c_rthree_numbers.tex` and `paper/tables/tab_robust.tex`, one table combining the earlier post-hoc re-analyses (multiplicity, equivalence) with the batch and model checks. `tab_posthoc.tex` is removed; `posthoc_revision.py` no longer writes a table (v1.0.3, output only; its results file is byte-identical).
- **Results IV-E:** batch-structure paragraph (batches 1-2 pooled; batch 5 all genetic PD, highest D2, slowest progression, longest duration). It states that donor characteristics and batch move together and this design cannot separate them, and gives the leave-one-batch-out ranges.
- **Results IV-F**, renamed "...Classifications and the Model": the multiplicity/equivalence paragraph is shortened, and a model paragraph is added (specification, convergence, heavy-tailed residuals, influence, quadratic time, covariate sensitivity, type-I error, coverage, donor bootstrap).
- **Abstract, Discussion, Conclusion:** "donor and batch effects could not be separated" added. The Discussion adds the convergent post-hoc evidence; Limitations adds the heavy-tailed residuals and model SE < bootstrap SE.
- **Section V history and deviations table:** list the batch/model checks.
- **Build:** 0 errors, 0 undefined, 0 overfull. Abstract 249 words. **14 pages (limit), page 14 nearly full.**

---

## 2026-12-29 (local session): review-3 results committed (full run by the user, exported with batches 1-2 pooled)

**EXPLORATORY, POST HOC.** The user ran `scripts/review3_batch_model.py` at commit `ce88440`; the analysis code there is identical to tag `review3-v1.0.0`. It ran with 500 replicates, in 2,444 s. Claude ran only `review3_export.py` on the aggregate output; the public `results/c2c2_review3.json` has batch groups 1-2 (13), 3 (15), 4 (13) and 5 (6). The refit reproduces the registered primary beta3 (−0.566).

- **Batch structure:** batch 5 is all genetic PD, with the highest SNCA (mean z +0.69), the slowest slopes (1.3 /y) and the longest duration at baseline (3.0 y). Batch 4 has the lowest SNCA (−0.62). Donor and batch characteristics are entangled.
- **Leave-one-batch-out:** the primary model ranges from −0.30 (p 0.36; without batch 3) to −0.92 (p 0.008; without batch 4); the S4 model from −0.08 to −0.69 (never p < 0.05). The sign is negative in every fit.
- **Covariates:** none −0.41 (p 0.08); onset + duration −0.38 (p 0.13); plus batch −0.36 (p 0.19). The registered −0.57 is the largest of these.
- **Diagnostics:** converged, no fallback; residuals symmetric but heavy-tailed (excess kurtosis 2.8; 0.6% beyond |3|); random-effect estimates close to normal. Quadratic time terms are not significant (p 0.71, 0.49), but adding them moves beta3 to −0.35 (0.83 SE). Max single-donor influence is 0.69 SE (2 donors > 0.5, none > 1).
- **Inference checks (500 reps):**
  - Primary: type-I error 6.6% (MC SE 1.1%; KS p 0.036, mildly anticonservative); 95% CI coverage 95.4%; donor bootstrap SE 0.39 against model SE 0.26, percentile CI −1.49 to −0.03, same sign in 97.8%.
  - S4: type-I error 4.0%; coverage 96.6%; bootstrap SE 0.39 against model SE 0.28, CI −1.22 to 0.28, same sign in 86%.

---

## 2026-12-29 (local session): review-3 export step (batch 1 merged into batch 2; user decision)

- Batch 1 has only 3 donors, so its per-batch shares would reveal counts (e.g. sex, genetic status). **User decision:** pool batch 1 with batch 2 in everything published.
- `scripts/review3_export.py` reads the local `data/derived/review3_batch_model.json` and writes the committed `results/c2c2_review3.json`. In `batch_structure`, batches 1 and 2 become one group "1-2" with exact pooling (n, combined mean, combined SD from within- and between-group sums of squares; shares weighted by donor count). It refuses to write if any group has fewer than 5 donors. Model estimates, including the leave-one-batch-out fits, are copied unchanged.
- Tested on the 20-replicate trial output. The full 500-replicate run is in progress on the user's machine. **The results file is committed only after export of the full run.**

---

## 2026-12-29 (local session): `review3_batch_model.py` written for the USER to run (third mock review)

The user decided to run the participant-level analyses in their own terminal; Claude reads only the aggregate output. Claude did **not** run this script on any real data. It was smoke-tested on synthetic data only (all steps ran; the donor-ID guard works).

- **Script:** `scripts/review3_batch_model.py`, tagged `review3-v1.0.0`. It reuses the registered model code unchanged (`models.fit_long` design, `lmm_fit_fallback`, `satterthwaite`). It stops if its refit does not reproduce `fit_long` or the committed primary beta3.
- **Analyses (all post hoc):**
  1. per-batch donor counts and mean/SD of D2, per-donor UPDRS III slope, covariates, visits and follow-up span;
  2. leave-one-batch-out beta3 (primary and S4);
  3. model specification, fallback log, random-effect SDs, residual/BLUP shape, a quadratic-time check, donor influence;
  4. covariate sensitivity (none; onset + duration; onset + duration + batch);
  5. parametric null simulation (type-I error), coverage at the fitted beta3, and a donor-level bootstrap, for the primary and S4 models (500 replicates each; about 40 min).
- **Output:** `data/derived/review3_batch_model.json` and `results/c2c2_review3.json` (aggregates only; nothing is written if any donor ID appears).
- **Run with the same `--s1` and `--ppmi-dir` arguments as `explore_batch.py`.**

---

## 2026-12-29 (local session): Second review response: text fixes and **EXPLORATORY, POST HOC** simulations (synthetic data)

The second HiTeX mock review came back as major revision (one reviewer: reject). This entry covers the text fixes (step 1) and both simulations. The batch allocation/overlap tables still need participant-level data and stay **on hold**.

**Simulations:** `scripts/sim_gates.py`, synthetic data only, seed fixed. Tagged `sim-gates-v1.0.0` before running. It reads committed aggregates for one count only. Outputs: `results/c2c_sim_gates.json`, `paper/generated/c2c_sim_numbers.tex`, `paper/tables/tab_sim.tex`.
- **A, ICC interval coverage** (79 lines measured once, 4 control runs; 20,000 reps): 95% as assumed, 92% with heterogeneous run variance, 93% when control runs share a batch. P(pass at ICC_hat ≥ 0.5) is 45% at true ICC 0.3 (76% with shared batch) and 82% at true ICC 0.7. The gate is a weak filter.
- **B, what the gate does to linkage** (n = 47, assumed slope reliability 0.6, donor-level OLS, 5,000 reps): the false-positive rate is unchanged (≤ 5% either way). False "equivalent" claims for an unstable phenotype (ICC 0.2, ρ 0.4) drop from 62% to 25%, because 60% are not tested. For a stable phenotype (ICC 0.8) the power cost is small: 47% vs 44% supported.
- **C:** 0 of 8 gating phenotypes (both registrations) have a 95% lower bound ≥ 0.5; 5 pass on the point estimate.

**Text fixes:**
- **Contribution (comment 2):** recast as a pre-registered, gated design built from established components. Zimmerman et al. 2021 (Nat. Commun. 12:738, doi 10.1038/s41467-021-21038-1, from Crossref) is cited in the Introduction and in Related Work (donor-level inference). The study is described as empirical and hypothesis-generating.
- **Comment 1:** "no association survives correction across both registrations" is stated in the abstract, introduction, discussion and conclusion.
- **Comment 3:** Section V has an "Analysis history" paragraph labelling each step P / A / H, and says that a strict reading of A0-4 would have stopped the study.
- **Comment 4:** Methods gives the variance-component derivation of the F interval, states its assumptions, and says that the gate uses the point estimate.
- **Comment 5:** "refined" label → "marker-module DA-neuron label".
- **Comment 6:** Methods says no phenotype entered a family by passing A0-5 (P3, P4 and D4 all failed), so no reported estimate is conditional on passing it, and the removed pathway results are exploratory.
- **Minor points:** the 47-donor linked sample and the fact that A0-1 excluded no donor are stated; the t-to-r mapping is called approximate for the LMM, and "16% of variance" is removed.
- **New Results subsection** IV-G with Table `tab:sim`.

Build: 0 errors, 0 undefined, 0 overfull. Abstract 246 words. **14 pages = the J-BHI regular-paper limit** (page 14 part-filled). No room left for growth in revision.

---

## 2026-12-29 (local session): Deviations tables merged

- One table, `tab:deviations`, in paper/sections/deviations.tex, with "Registration 1" and "Registration II" blocks under a shared caption and header.
- The scripts now write rows only: `scripts/paper_c2c1.py` writes `tables/tab_c2c1_deviations_rows.tex`, and `scripts/paper_c2c2.py` writes `tables/tab_c2c2_deviations_rows.tex`. The old `tab_c2c1_deviations.tex` and `tab_c2c2_deviations.tex` are removed. Row content is unchanged.
- The rows are read with the TeX primitive `\@@input`, because LaTeX's `\input` breaks inside a tabular. Cross-references in Section V and in the Discussion now point to `tab:deviations`.
- Build: 0 errors, 0 undefined, 0 overfull. Still 13 pages (page 13 is part-filled).

---

## 2026-12-29 (local session): Reference URLs dropped

- `CTLuse_url = {no}` added to the IEEEtranBSTCTL entry in paper/c2c_refs.bib, so "[Online]. Available: URL" no longer prints. The url fields stay in the bib.
- Checked: every cited entry still has a journal/DOI locator; the only url-only entry (wang2026cellmaster) is not cited.
- Build: 0 errors, 0 undefined, 0 overfull. 14 → **13 pages** (page 13 is part-filled with references).

---

## 2026-12-29 (local session): Review response, text fixes and **EXPLORATORY, POST HOC** aggregate re-analyses

The user ran the HiTeX Review (mock J-BHI review, major revision, 7 major comments). This entry covers the text fixes and the analyses that need only committed aggregates. Items that need participant-level data (per-batch SNCA distributions and within-batch diagnostics; replicate-level control-run values; DA-label threshold sweep) are **on hold** pending the user's decision on the PPMI AI-tools appendix and the FOUNDIN-PD DUA.

**Post-hoc script:** `scripts/posthoc_revision.py`. It reads committed `results/` only and writes `results/c2c_posthoc_revision.json`, `paper/generated/c2c_rev_numbers.tex` and `paper/tables/tab_posthoc.tex`. Tagged `posthoc-rev-v1.0.0` before running. `v1.0.1` (caption wording) and `v1.0.2` (table column width) are cosmetic and leave the numbers unchanged. The rebuilt 90% CIs of r match the stored ones (max diff 1e-16), and the recomputed classes match the registered ones.

- **Gate-restored families (comment 2):** with the tests removed by A0-5 put back, R1 H1 (m = 3) and R2 secondary (m = 7) each have 0 supported tests.
- **Study-wide (comment 3):** over all 18 confirmatory tests, the primary H1-DA has BH q = 0.36 and Holm p = 0.67, and no test has q < 0.05. With the gate-removed tests added (m = 21), q = 0.42.
- **Equivalence (comment 7):** at Δ 0.30 / 0.40 / 0.50, equivalent counts are R1 0/6/10 and R2 0/4/6. With family-adjusted (Bonferroni) TOST at 0.40: R1 2, R2 1.
- **Batch-adjusted primary (comment 1):** r = −0.26, 90% CI −0.52 to 0.08, which classes as inconclusive. 5 batches with 3 to 15 donors each (from the committed `c2c2_explore_batch.json`).

**Text fixes:**
- **Gates:** Methods no longer says all gates are computed without clinical outcomes; A0-5 is named as outcome-dependent selection.
- **Registration II:** described as a prospectively specified analysis in an already-examined cohort, not an independent replication.
- **Stability (comment 4):** the ICC is described as a limited technical proxy (four runs of one line, 3 df).
- **DA label (comment 5):** claims narrowed to "cells this procedure labels"; marker enrichment is not independent validation.
- **A0-4 (comment 6):** labelled an amended gate decision. The registered rule stopped linkage only on a fail and did not define what "partial" allows; the reviewer's "would have stopped linkage" is not quite right, and the text says exactly what happened.
- **Equivalence (comment 7):** described as per test and margin-dependent; the ±0.40 margin is a convention.
- **Batch (comment 1):** the batch-adjusted estimate is now central in the abstract, results, discussion and conclusion, and the SNCA result is called a candidate for replication.
- **New Results subsection** IV-F "Exploratory, Post Hoc: Robustness of the Classifications", with Table `tab:posthoc`.
- **Tables:** the registration-II deviations table lists the re-analyses.

Build: 0 errors, 0 undefined, 0 overfull. Abstract 248 words. **14 pages** (page 14: 6 lines).

---

## 2026-12-28 (local session): Section V (Deviations from the Registrations) written

- New paper/sections/deviations.tex: intro paragraph (tags before data, failed versions listed, no registered hypothesis/model/threshold/rule changed after clinical data), one paragraph per registration, then both tables.
- New generated table tables/tab_c2c1_deviations.tex (scripts/paper_c2c1.py, `deviations_table`), from this log: A0-4 v0.1.0 fail / v0.2.0 partial and the "partial allows linkage" decision (after v0.2.0, before clinical data); A0-4 analysis set (79 donor lines, control excluded); primary DA phenotype changed before filing; analytic power overstated, simulation added after filing; implementation readings fixed in `prereg-v1.0.0`; prior exposure; exploratory E1-E5 / composition check not reported in the paper.
- tables/tab_c2c2_deviations.tex: new "Prior exposure" row (all-cell phenotypes linked in registration 1; no DA-neuron phenotype linked before filing).
- The data-handling disclosures (identifiers printed to the local chat) are **not** in the paper; that is the user's decision.
- Build: 0 errors, 0 undefined, 0 overfull; 13 pages (page 13: 6 lines of references).

---

## 2026-12-28 (local session): Data and Code Availability; Acknowledgment updated

- Data and Code Availability (paper/main.tex): OSF s6w9c and 4pzxa; GitHub repo; Zenodo 24156791, 24494010, 24526514; participant-level data not shareable by the authors; PPMI (Study Data downloaded 2026-11-12, Curated Data Cut v.2026-08-10) and FOUNDIN-PD under their DUAs; Jerber eQTL summary statistics (Zenodo 4651413).
- Acknowledgment: the user's funding paragraph first, unchanged. Then the PPMI data-source and funding statements, verbatim from the PPMI Publication Policy (Sept. 2024, requirement 1), with date, RRID:SCR_006431 and the full partner list from "PPMI Funding Partners" (May 2026). Then a FOUNDIN-PD statement that is **not** verbatim (foundinpd.org is a JS app; no wording retrievable).
- Build: 0 errors, 0 undefined, 0 overfull; 12 pages (page 12 has 6 lines of references).

**User items:**
- [ ] Check the FOUNDIN-PD acknowledgment wording against the FOUNDIN-PD DUA.
- [ ] Read the AI-tools appendix in the PPMI policy PDF (v6.0, Dec. 2026; titled "Conflict of Interest Policy", presented as a DUA appendix). It states that applying AI agents to individual-level PPMI data is prohibited even where sharing is prevented. Decide whether earlier local runs are affected; contact PPMI.Publications@indd.org if needed.
- [ ] Before journal submission: upload to the PPMI DPC ("Submit a Manuscript or Abstract"; two-week review). After publication: email the DPC with subject "Upcoming Publication from PPMI Analysis" (policy gives both PPMI.Publications@ and PPMI.Publication@indd.org; confirm which).
- [ ] Re-check the PPMI partner list just before submission.

---

## 2026-12-28 (local session): Conclusion written

- Conclusion (paper/main.tex, Section VII), two paragraphs as requested: (1) conclusion: the design, the single supported test stated with its batch-adjusted estimate, bounded nulls and gate failures, association not prediction, needs replication; (2) future work: independent cohort with a frozen model and gain over clinical covariates, batch-balanced design with repeated differentiations, more stable protocols for gate-failing phenotypes, age-retaining methods.
- Numbers are generated macros. No new references.
- Build: 0 errors, 0 undefined references, 0 overfull boxes; 11 pages.

---

## 2026-12-26 (local session): Discussion written

- New paper/sections/discussion.tex (Section VI), input from main.tex. Subsections: weight of the primary result (multiplicity across both registrations, winner's curse for a narrowly met primary, batch modelling; primary and batch-adjusted estimates stated together); consistency across sensitivity analyses and registration 1; direction not interpreted (reprogramming caveat, Drouin-Ouellet); what the gates showed; design implications; association, not prediction; limitations.
- All numbers are generated macros; no new numbers typed by hand.
- Three references added, metadata from Crossref by DOI: Button et al. 2013 (power failure), Ioannidis 2008 (inflated associations), Singleton et al. 2003 (SNCA triplication). bib_clean.py applied.
- EMBC companion still not cited (user decision); placeholder comment kept in main.tex.
- Build: 0 errors, 0 undefined references, 0 overfull boxes. Paper is now 11 pages (J-BHI charges beyond 8; ~10 expected).

---

## 2026-12-26 (local session): Abstract written; minus signs fixed

- Abstract (paper/main.tex): one paragraph, 248 words, no citations. All numbers are generated macros. Covers data (FOUNDIN-PD / PPMI), the gated pre-registered design (osf.io/s6w9c, osf.io/4pzxa), the registration-1 null (0/10 supported, 6 equivalent, 4 inconclusive), the G-eQTL positive control, and the registration-II primary estimate stated together with its batch-adjusted estimate. Framed as association, not prediction.
- Minus signs: scripts/paper_c2c1.py and paper_c2c2.py now format negatives as `\ensuremath{-}` instead of `$-$`, so they print as a true minus in both text and math. Regenerated generated/*.tex and tables/*.tex from committed results/; diff checked: only the minus encoding changed, no values. PDF text has 0 hyphen-negatives.
- Build: 0 errors, 0 undefined references, 0 overfull boxes; 10 pages.

---

## 2026-12-23 (local session): EMBC companion citation removed (user decision)

- The placeholder `kanu2027embc` entry was removed from `c2c_refs.bib`, together with its Introduction sentence and the Discussion-outline cite.
- The user will revisit once the EMBC paper is properly drafted. The Introduction now reads as it did before the citation was added.

## 2026-12-23 (local session): EMBC companion cited (placeholder entry)

- Search: the companion EMBC 2027 paper is **not public**. Crossref and the web show nothing; it is not yet submitted (deadline 2027-01-24), and the repo has no `paper/embc/` draft.
- Added `kanu2027embc` to `c2c_refs.bib` as `@unpublished`. It uses the **working title** from the 2026-11-25 content split. Its note reads "Manuscript in preparation for ... EMBC 2027".
- Cited in the Introduction ("a companion study quantifies how reliable such phenotypes are across batches ... this paper does not repeat those analyses") and in the Discussion outline.
- **To do:**
  - Set the real title when the EMBC paper is finalized.
  - After submission, change the note to "under review".
  - Add the DOI and pages once it is published.

## 2026-12-23 (local session): Introduction written

- `paper/sections/intro.tex`, input under Section I. Its argument runs in four steps:
  - PD progression varies; iPSCs give access to a donor's DA neurons; FOUNDIN-PD makes per-donor linkage to PPMI possible.
  - The question is posed as association. Evidence from AD, schizophrenia and ALS is cited, and PD is described as having only exploratory or group-level links.
  - The design follows from the problem: in-vitro phenotypes vary, cultures are mixed and reprogramming resets age, which motivates gates, pre-registration and equivalence.
  - Four contributions and the paper's organization close the section.
- Numbers come from generated macros. The primary estimate is stated together with its batch-adjusted estimate. There is an explicit "association, not prediction" paragraph.
- TODO in the source: cite the EMBC 2027 companion once it can be cited.
- Build: 10 pages, the last of which is reference overflow. Discussion and Conclusion are still to come, so the page budget needs attention (see the J-BHI limits note in `main.tex`).

## 2026-12-23 (local session): Prior iPSC-to-clinic work searched; Related Work table

- **Literature search** (Europe PMC API and web): studies relating a phenotype of patient-derived neurons to the same donor's clinical data.
  - **Found outside PD:**
    - Alzheimer's: Lagomarsino 2021 (53 donors, cognitive decline) and Ng 2022.
    - Schizophrenia: Page 2022.
    - Sporadic ALS: Bye 2025 (100 patients, donor survival).
    - ALS8: Oliveira 2020.
  - **In PD,** only exploratory or group-level links were found (Corenblum 2023, van den Hurk 2022). Drouin-Ouellet 2022 shows that iPSC reprogramming erases donor-age phenotypes that directly converted neurons keep, which is a limitation for this design.
  - **Excluded:** Fujimori 2018 (no clinical link in the abstract). Also excluded: an unverified review mention of a PD UPDRS correlation (the primary paper was not found).
  - All 6 new entries were added from Crossref with full author lists. Claims about them come from their abstracts.
- **Related Work, subsection C** was rewritten: cross-disease evidence, then PD, then the iPSC age-reset caveat. The "to our knowledge" gap statement still holds after the search.
- **New Table I** (`tab:related`): 12 studies and this work, compared by disease, cells (donors), readout and relation to the donor's clinical data.
- **Float placement:** Related Work is now input after Fig. 1, and the generated tables use `[t]` instead of `[!t]` (in `paper_c2c1.py` and `paper_c2c2.py`). This removed two overfull float pages.
- `bib_clean.py`: Vietnamese and Slavic accents added. A `@preamble` fallback for `\h` was added to the bib.
- Build: 9 pages, no undefined references, no overfull boxes.

## 2026-12-23 (local session): Related Work drafted; bibliography completed

- **Related Work** (`paper/sections/related.tex`, input after the Introduction), five subsections: iPSC DA-neuron models of PD; population-scale resources and genetic validation; linking cell phenotypes to the donor; clinical progression and its correlates; pre-registration and equivalence testing. 31 references. Each claim about a cited paper is taken from its published abstract (Crossref or Europe PMC). The section keeps the association framing and ends each part on how this study differs.
- **Bibliography:**
  - `newref.bib` was removed in the HiTeX push. The Lakens and Koo entries were restored into `c2c_refs.bib`, and the Jerber key was updated.
  - `scripts/bib_clean.py` converts Unicode to LaTeX escapes and protects capitals.
  - `scripts/bib_crossref.py` fills volume, issue, pages and DOIs from Crossref. Title-search matches need a title and first-author match.
  - Hou and Ji now cite the published Nature Methods version.
  - The IEEE et-al. rule is on: more than 6 authors prints as first author et al.
- Build: 8 pages, no undefined references, no overfull boxes.

## 2026-12-09 (local session): Result figures rebuilt to IEEE print standard

The forest plots (paper Figs. 2 and 3) were not legible at print size: most text printed at about 4-5 pt, the two figures used different tools and styles, and Fig. 2 was matplotlib output, which App Control now blocks.

- New shared renderer `scripts/figures/forest_svg.py`. The figures are drawn at final size: 516 pt wide, equal to IEEE `\textwidth`, and placed at scale 1.0. Text is 8 pt, ticks 7.5 pt, Arial.
- Text widths are measured from the Arial TTF. The script refuses to write a figure if any text overruns its column or a CI leaves the axis.
- Layout is table-style: label, forest, n, r, 90% CI, p or q, and class.
  - Class is shown by colour, marker shape and the word, so it reads in grayscale.
  - Gated-out rows are grey, with no p or q.
  - The shaded band is the equivalence region, |r| < 0.40.
- `fig3_forest.py` now reads `results/c2c1_registration1.json` instead of `data/derived`. `fig5_forest.py` reads `results/c2c2_models_da.json`. Both read aggregates only.
- Both figures are now `figure*` at `\textwidth`; Fig. 2 was previously at column width. The captions now explain the columns and say which rows report p and which report q.
- The stale `fig3_forest.png` was removed.
- Build: 7 pages, no overfull boxes.

To rebuild: run `python -I scripts/figures/fig3_forest.py`, then `fig5_forest.py`, then `svg2pdf.py` on the two SVGs.

## 2026-12-09 (local session): Framing check: association, not prediction

The user asked whether the study predicts or associates. **It tests association.** The registered LMM estimates β₃ in 47 donors. No model is fitted for new donors, there is no held-out or independent cohort, no prediction metric is used, and nothing is causal. The only predictive model is the A0-4 day-0 classifier, which predicts differentiation yield, not a clinical outcome. The user confirmed that no independent cohort and no several-hundred-donor sample are available.

The manuscript was read in full for wording that implies prediction, causation or more certainty than the data support. Fixed:
- **Methods, problem formulation:**
  - "whether $P_i$ predicts" is now "is associated with".
  - New sentence: this is an association test in an observational sample, not a predictor; there is no out-of-sample evaluation and no causal claim; with these donors the tests mainly bound effect size.
- **Methods, A0-4:** the elastic net is now labelled "the only predictive model in the study; it predicts differentiation yield, not clinical outcomes".
- **Methods, LMM:** β₃ was "the change in progression rate per SD". It is now "the difference in progression rate between donors whose phenotypes differ by one SD, covariates fixed".
- **Methods, phenotypes:** "effects are per SD" is now "estimates are per SD".
- **Results, primary:**
  - "In these donors" added.
  - New sentence: an in-sample association, not evaluated as a predictor on other donors.
- **Results, other wording:**
  - "equivalent to zero" now reads "equivalent to zero within ±0.40" (H4).
  - "primary effect" now reads "primary estimate".
  - "therefore track" now reads "suggests … partly reflect" (DA-label calibration).
  - "explains why" now reads "is consistent with" (batch check).
- **Outline notes in `main.tex`:**
  - The Introduction note now asks an association question.
  - The Abstract note bans "predicts", "biomarker", "drives" and "protective".
  - The Discussion note lists what a predictive claim would need: a frozen model, out-of-sample or independent-cohort evaluation, the gain over clinical covariates, and several hundred donors.

No equations were added or removed, so the Fig. 1 equation numbers are unchanged. Build: 7 pages, clean.

## 2026-11-26 (local session): Fig. 1 redesigned as an IEEE-style system model; title shortened

- **Title** (user's choice from five options): *Cell-to-Clinic: Gated Linkage of iPSC Neuron Phenotypes to Parkinson's Progression*.
- **New Fig. 1** (`scripts/figures/fig1_system.py` → `paper/figures/fig1_system.{svg,pdf}`, full width): a block diagram of the architecture only, with no results.
  - Layout: a U-shaped pipeline. The cellular branch (FOUNDIN-PD → single-cell processing → phenotypes → pre-link gates) and the clinical branch (PPMI → outcome derivation → A0-1) run along the top. A "registration lock" line follows. Below it, the bottom tier runs from linkage models to the decision rule to the reported result. Dashed paths mark gate failures ("not tested") and the labelled post-hoc analysis.
  - Each block cites the Section II equations it implements. The numbers are read from the LaTeX `.aux` file (`--aux`); the script refuses to run if a label is missing, so the figure cannot drift from the text.
  - Vector output via `svg2pdf.py`; grayscale-safe (state is shown by line style, with blue shading only for gates); text prints at about 8 pt.
- The old `fig1_gates.{png,pdf}` (matplotlib, mixed design and results) is no longer used by `main.tex`; the gate values now live in Table I. The files are left in the repository.
- Rebased onto the user's HiTeX edits (bold headings, colons after run-in heads); no conflicts. Build: 6 pages, compiles cleanly.
- **Build order for Fig. 1:** compile LaTeX, then run `python -I scripts/figures/fig1_system.py --aux <build>/main.aux`, then `svg2pdf.py`, then recompile. Rerun this whenever the equations in `methods.tex` change.

## 2026-11-26 (local session): J-BHI Methods and Results drafted (engineering style, equation-driven)

- **`paper/sections/methods.tex`.** Requested by the user: an engineering-paper Methods section in which each step is an equation with a short explanation. 25 numbered equations, covering:
  - the gate formalism (gate predicates and the linkable set);
  - cell QC, module score and DA label, with threshold calibration;
  - the pseudobulk, gene-set score and composition residualisation;
  - the elastic net for A0-4, the ICC and its F-based CI, and the A0-1 rule;
  - the G-eQTL model, concordance and π1 with their null;
  - the LMM, REML objective, Satterthwaite t/ν and the fallbacks, plus OLS for H3;
  - partial r, TOST, BH and the decision rule, with A0-5 coherence;
  - the exploratory within/between-batch decomposition.

  Every equation was checked against the frozen code (`models.py`, `lmm.py`, `phenotypes*.py`, `da_relabel.py`, `day0_gate_v2.py`, `eqtl_replication.py`, `explore_batch.py`) and the registrations.
- **`paper/sections/results.tex`** has six parts: pipeline validation (A0-6, A0-4 partial); registration 1 (gates, 0 of 10 supported); DA labels and the registration-II gates (calibration at the grid edge reported, G-icc, G-eQTL for the new, old and all-cell labels); the registration-II primary, secondary, H4 and sensitivity results; and the batch check, labelled **exploratory, post hoc**. Every number is a macro; there are no typed results.
- **New generator `scripts/paper_c2c1.py`.**
  - `export` copies registration-1 and pre-link **aggregates** from `data/derived/` into `results/c2c1_registration1.json` and `results/c2c2_prelink.json`. These hold counts, ICCs, model estimates and class counts only, with no IDs or per-line values.
  - The default mode writes `generated/c2c1_numbers.tex` (67 macros), `tables/tab_gates.tex` (every gate of both registrations, full page width) and `tables/tab_c2c1_tests.tex` (generated but not used yet; Fig. 3 shows the same tests).
- **`scripts/paper_c2c2.py`** gains 15 macros: H4 r, SAA, D4 descriptive, the G-eQTL old/all-cell labels, the batch within p and the media share.
- **Wording checks against the data:**
  - All five registered sensitivity estimates are negative, so "the direction held" is accurate.
  - Whether the FOUNDIN control runs share a batch is not established, so the text calls them technical replicates only.
- **Build:** 7 pages, compiles cleanly with no overfull boxes. Figs 1, 3 and 5 are in place. The Introduction, Discussion, Conclusion and Abstract are still outlines.

### For the planning session
- Review the Methods and Results for framing. Points to look at:
  - the DA-label paragraph, which says the new label was chosen for specificity, not agreement (calibration r 0.59 vs 0.79);
  - the statement that the A0-4 "partial → proceed" rule was decided after the gate ran;
  - the length against the J-BHI page limit.

## 2026-11-26 (local session): `paper/main.tex` rebuilt as the J-BHI manuscript skeleton

- **Deviation from the planning request:** the user asked for `paper/main.tex` itself to be retargeted, so I did not create a separate `paper/jbhi/`. `main.tex` looks like the file the user edits in HiTeX. The old TCBB/compsoc skeleton for the lineage-clone study was replaced; it is still in git history (commit `c31057b` and earlier).
- **Template:** `\documentclass[journal]{IEEEtran}` (J-BHI; not compsoc). Header `\markboth{IEEE Journal of Biomedical and Health Informatics}`; keywords updated.
- **Section outline follows the planning entry:**
  - Introduction;
  - Data (FOUNDIN-PD, PPMI);
  - framework and gates (Fig. 1);
  - registration 1 (Fig. 3, renumbered Fig. 2 in the manuscript);
  - DA-neuron phenotypes and G-eQTL (`\input{sections/c2c2_geqtl_methods}`);
  - registration II, with sensitivity and an exploratory batch subsection (Fig. 5, renumbered Fig. 3);
  - deviations (`\input{tables/tab_c2c2_deviations}`);
  - Discussion; Conclusion; data/code availability; acknowledgment.
- **Text so far:** sections are comment outlines. The only prose is the data-source sentence and the registration II primary-result sentence. All numbers come from `\input{generated/c2c2_numbers}`.
- **References:** new `paper/c2c_refs.bib` with 9 entries: FOUNDIN-PD, PPMI, MDS-UPDRS, SAA, NSD-ISS, BH, Storey, Satterthwaite, Nosek. They were entered from memory and are marked "verify against Crossref". Jerber and Lakens are reused from `newref.bib`.
- **Build:** latexmk compiles cleanly to 4 pages, with no overfull boxes. The deviations-table column widths in `scripts/paper_c2c2.py` were narrowed by 0.4 cm to fit the J-BHI text width; no numbers changed.

### Still to do for the J-BHI skeleton
1. Write a registration-1 numbers generator: aggregates from `data/derived/models.json` to `results/`, then macros. The registration-1 numbers and deviations are placeholders for now.
2. Write the Fig. 1 caption.
3. Confirm the J-BHI limits (page count, abstract length) with the planning session or the user before drafting prose.

## 2026-11-26 (planning session): **DECISION: J-BHI is the journal target** (confirmed by the user)

- **Journal: IEEE Journal of Biomedical and Health Informatics (J-BHI), regular submission.** TCBB and TBME are out because of quartile (the user reports TBME is JCR Q2). LetPub lists J-BHI as Q1 in all four JCR categories: Math & Comp Biol 5/67, Medical Informatics 7/54, CS Information Systems 23/267, CS Interdisciplinary Applications 27/185. The user will confirm the year on the library JCR.
- **No J-BHI special issue fits.** As of 2026-11-25 the open calls are drug discovery (due 2026-12-31), agentic AI and edge-AI digital twins. Submit through the regular track.
- **EMBC 2027 stays** as the companion conference paper. It covers reliability and design, with no clinical results; J-BHI carries the full study. See the 2026-11-25 entry below.
- **J-BHI is the main paper.** If the two compete for time, J-BHI quality comes first. The EMBC deadline (2027-01-24) is fixed, so EMBC still gets drafted first.

### For the local session: J-BHI specifics
1. Create `paper/jbhi/` with `\documentclass[journal]{IEEEtran}` (the IEEE journal template used by J-BHI). Leave the old `paper/main.tex` untouched.
2. Before drafting, check the J-BHI author guidelines (embs.org/jbhi). The user or the planning session can confirm the limits. Typical J-BHI limits: about 10 pages double-column (overlength fees beyond 8), structured abstract up to 250 words, index terms, and author bios/photos at acceptance.
3. Proposed outline:
   - Introduction
   - Data (FOUNDIN-PD, PPMI)
   - Pre-registered framework and gates
   - Registration 1 results (all-cell, null)
   - DA-neuron phenotypes, G-eQTL, and the registration II gates
   - Registration II confirmatory results with sensitivity analyses
   - Deviations
   - Discussion: multiplicity across registrations, batch attenuation, winner's curse, and the design implications that point to the EMBC paper
   - Conclusion
   - Data/code availability
4. Reuse the generated assets (`c2c2_numbers.tex`, `tab_c2c2_deviations.tex`, `c2c2_geqtl_methods.tex`, Figs 1/3/5). All numbers go through `\input` from `results/`; none are typed in by hand.
5. Cite the EMBC paper as "under review" and keep the reliability and design results to a short summary.
6. Report the page count against the limit, and list anything that will need supplementary material.

### Timeline (unchanged)
- J-BHI skeleton by 2026-12-18.
- Full draft by the end of January 2027.
- February 2027: Prof. Kim review, then PPMI DPC review (2 weeks), then end the OSF embargoes and submit. Target end of February.

## 2026-11-25 (planning session): **DECISION UPDATE: two IEEE papers, EMBC 2027 conference + IEEE journal** (replaces the scope in the entry below)

### Decided by the user
- Both a **conference paper (EMBC 2027)** and a **journal paper**, both IEEE. TCBB is out (the user is unsure of its quartile).

### Journal target (planning-session recommendation)
- **IEEE Journal of Biomedical and Health Informatics (J-BHI)** as first choice. (2026-11-26: TBME dropped as backup, the user reports it is JCR Q2. LetPub lists J-BHI as Q1 in all four of its JCR categories; no other IEEE Q1 journal fits this study, so any backup will be non-IEEE and decided later.)
- A third-party metrics site lists J-BHI IF 8.18 (2025), above 96% of journals. The user should confirm the JCR/SJR quartile through the library before submitting.

### How the two papers are split (so they can run in parallel without the ~70% new-content problem)
| | EMBC 2027 (4–7 pp, due 2027-01-24) | J-BHI (full paper) |
|---|---|---|
| Question | How reliable are iPSC DA-neuron phenotypes across differentiation batches, and what does that mean for cell-to-clinic study design? | Do iPSC DA-neuron phenotypes track the donor's clinical progression? A gated, pre-registered test. |
| Content | Jerber across-batch reliability atlas (A2); cell sampling vs batch (A3); FOUNDIN control-run comparison (E5); design curves (A4) | Framework and gates; registration 1 (all-cell, null); DA-label refinement + G-eQTL; registration II (primary met narrowly, batch-attenuated); deviations; discussion of multiplicity and winner's curse |
| Clinical results | **None**. Only the PPMI slope reliabilities (λ) enter the design curves. | All confirmatory and sensitivity results |
| Overlap | — | Cites EMBC for the reliability and design results; repeats them only as a short summary |

- The cover letter for J-BHI discloses the EMBC paper (under review or accepted) and the non-overlap.
- If EMBC invites a TBME special-issue extension, decide then (it would conflict with J-BHI for the same material).

### Timeline
| By | EMBC | Journal |
|---|---|---|
| 2026-12-06 | Skeleton (IEEE conference template), Figs: atlas, cell vs batch, design curves | — |
| 2026-12-18 | Full draft; planning review | Skeleton (J-BHI template), figure list |
| 2026-12-31 | Prof. Kim review | — |
| 2027-01-08 | **PPMI DPC review** (λ comes from PPMI data, so assume it applies) | — |
| 2027-01-22 | Submit EMBC | Full draft by end of Jan |
| 2027-02 | — | Prof. Kim review; **PPMI DPC review**; end OSF embargoes; submit J-BHI (target end Feb) |

### For the local session
1. **EMBC:** `paper/embc/` with `IEEEtran` (conference). Figures: across-batch atlas, cell-sampling vs batch, design curves (Fig. 4 exists), plus a small schematic. Numbers via `\input` from `results/` only.
2. **Journal:** `paper/jbhi/` with the IEEE journal template (`IEEEtran`, journal). Rebuild from the existing generated pieces (`c2c2_numbers.tex`, the deviations table, G-eQTL methods, Figs 1/3/5). Leave the old `paper/main.tex` alone; it holds another study's text.
3. Both papers: the PPMI acknowledgment (download date, RRID:SCR_006431, full funder list), FOUNDIN-PD/MJFF wording, and data/code availability (OSF s6w9c and 4pzxa; Zenodo 24156791, 24494010 and 24526514).
4. Report page counts and anything that does not fit.

## 2026-11-25 (planning session): **DECISION: target IEEE EMBC 2027, not TCBB**

### Decided by the user
- **No TCBB submission.** The target is an IEEE paper at **EMBC 2027** (Singapore, 11–15 July 2027).
- **Full-paper deadline: 24 January 2027** (from an events listing; confirm on the official EMBC 2027 call for papers when it appears).
- 2026 format, to check against the 2027 call: 4–7 pages, IEEE conference template, single-blind review; Xplore and PubMed indexing only if presented in person.

### Scope (planning-session recommendation; TCBB dropped, so no reason to split)
One EMBC paper on the whole study, compressed:
- **Title (working):** "Cell-to-Clinic: A Gated, Pre-Registered Framework for Linking iPSC Neuron Phenotypes to Parkinson's Progression."
- **Sections:**
  1. framework and gates;
  2. registration 1 (all-cell; 0 of 10 supported);
  3. reliability work without clinical data (DA labels, Jerber across-batch atlas, cell sampling vs batch);
  4. registration II (G-eQTL passes; primary met narrowly, p 0.040, batch-attenuated to p 0.20);
  5. design guide (donors needed).
- **Figures (max 4):**
  - Fig. 1, framework and gate flow;
  - Fig. 2, combined forest plot (registration 1 + registration II);
  - Fig. 3, across-batch reliability atlas;
  - Fig. 4, design curves.
  - Everything else goes to a supplement or the repository.
- **Framing:** as in the 2026-11-25 planning review. State both estimates, the multiplicity across registrations, and the winner's curse. Present it as a "signal needing replication".
- A later journal extension stays possible (EMBC's TBME special-issue invitation, or another IEEE journal) with substantial new material.

### Timeline (working back from 24 Jan 2027)
| By | What | Who |
|---|---|---|
| 2026-12-06 | EMBC skeleton (IEEE conference template), condensed figures, all numbers via `\input` from generated files | local |
| 2026-12-18 | Full first draft | local + planning review |
| 2026-12-31 | Co-author (Prof. Kim) review; revisions | user |
| **2027-01-08** | **Send to PPMI Data and Publications Committee** (administrative review, 2 weeks; required for external publications) | user |
| 2027-01-22 | End both OSF embargoes (or confirm reviewer access); final checks; **submit** (2 days of margin) | user |

### For the local session
1. Create `paper/embc/` with the IEEE conference template (`IEEEtran`, conference mode). Leave the old `paper/main.tex` untouched, or archive it, since it holds another study's text.
2. Build Figs 1–4 as above from aggregate outputs (SVG → PDF route). The combined forest plot merges Fig. 3 and Fig. 5.
3. Write a numbers file for the EMBC paper from `results/` only, as for C2C-II.
4. Add the acknowledgments: the PPMI data-access statement (with the download date and RRID:SCR_006431), the PPMI funder statement (full partner list from ppmi-info.org), and FOUNDIN-PD/MJFF Tier 3 wording. Add data and code availability: OSF s6w9c and 4pzxa; Zenodo 24156791, 24494010 and 24526514.
5. Report the page count and any content that does not fit.

### Open for the user
- DUA check on the PATNO printed in chat.
- Fig. 2 (per-line plot) is no longer needed in EMBC; drop it.
- Travel and registration for Singapore (in-person presentation needed for Xplore).

## 2026-11-25 (planning session): review of the Cell-to-Clinic II results; what remains before submission

### Verdict
The analyses are complete; nothing more needs running. G-eQTL was done before linkage, the deviations are logged, and the results are archived (Zenodo 10.5281/zenodo.24526514). What is missing is all manuscript and compliance work (list below).

### Framing of the primary (agree with the local reading, plus one point)
1. **Report it as registered:** H1-DA met (β −0.57, p 0.040, partial r −0.39). Give the batch-adjusted estimate (−0.37, p 0.20) **in the same sentence**, in the abstract as well as the results. Suggested wording: "a pre-registered association that met its threshold narrowly, attenuated by a third under batch adjustment, and likely overestimates the true effect; replication at ~160–220 donors is needed (Fig. 4)."
2. **Added point: multiplicity across registrations.** SNCA was tested twice: all-cell P2 in registration 1 (r −0.18, inconclusive), and DA-neuron D2 here. The phenotypes are correlated and the second test was designed after the first was known. A sceptical reader will treat these as two attempts at one question; under Bonferroni over the two, 0.040 > 0.025. Say this ourselves in the discussion. It does not change the registered class, but it is the strongest objection and better pre-empted.
3. **Direction (higher DA-neuron SNCA goes with slower progression):** report it without a mechanism story. Note that it runs against simple SNCA-dosage expectations, and that composition and batch could contribute. No causal language.
4. **Do not highlight H3 D2 by SAA** (p 0.019, q 0.11; only 7 SAA−). Leave it in the table.
5. **G-eQTL:** say it rests on 28 array-typed eQTLs and confirms genetic signal in the pseudobulk, not that the new label is more DA-specific than the old.
6. **Batch check:** exploratory, post hoc; one sentence plus a supplementary table.

### The five implementation readings (accepted without review)
I have reviewed them now; all five are reasonable and none needs a rerun.
- Reading 1 (H4, literal "as registration 1" adjustment) is the most defensible choice.
- Reading 4 (sensitivity scope) matches §7.
- In the paper, keep the honest statement that they were fixed by the author before linkage, plus "reviewed afterwards by the co-author/planning session; no changes".

### Paper structure (one paper, TCBB)
- **Framework**
- **Registration 1:** all-cell phenotypes; 0 supported.
- **What the null taught us, without clinical data:** DA-label refinement, Jerber across-batch reliability atlas, cell-sampling vs batch.
- **Registration II:** DA-neuron phenotypes; G-eQTL gate; primary met but fragile.
- **Design guide:** Fig. 4.
- **Discussion:** multiplicity, winner's curse, batch, iPSC aging.

### Before submission (checklist)
- [ ] **Local:** rebuild `paper/main.tex` for Cell-to-Clinic. The current body is another study's text. `\input` the generated numbers, tables and sections; Figs 1, 3, 4, 5.
- [ ] **Local:** add the data and code availability statement:
  - OSF s6w9c and 4pzxa;
  - Zenodo 24156791, 24494010 and 24526514;
  - aggregate results only; PPMI and FOUNDIN-PD access via LONI.
- [ ] **User:** DUA check on the PATNO printed in chat; decide Fig. 2 (binned version suggested).
- [ ] **User: PPMI publication policy.** External manuscripts go to the PPMI Data and Publications Committee for **administrative review before journal submission**, uploaded via "Submit a Manuscript or Abstract" on the PPMI site. The committee has two weeks. Use the required acknowledgment: the data-access date statement with RRID:SCR_006431, plus the full funding-partner statement. Source: ppmi-info.org PPMI publication policy. Plan the timeline around these 2 weeks.
- [ ] **User:** at submission, end both OSF embargoes early, or give reviewers access, so the registrations can be checked.
- [ ] **User:** co-author (Prof. Kim) review of the draft.
- [ ] **Optional:** external replication. No suitable cohort is known; treat it as a limitation, not a blocker.
- Aspera (expires about 2026-12-11): nothing further is needed for this paper.

## 2026-11-25 (local session): Status: user's items 1, 3 and the batch check done; what is open

The user's request "do 1 (archive) and 3 (figures/tables), and approve the batch check" is complete. The details are in the two entries below. All tags (`prereg-II-v1.0.0`, `g-eqtl-v1.0.0` (failed, reported), `g-eqtl-v1.1.0`, `models-da-v1.0.0`, `results-II-v1.0.0`, `explore-II-v0.1.0`) are pushed. The working tree is clean.

**Headline for the write-up:** H1-DA is supported (β −0.57, p 0.040, partial r −0.39). It is fragile, though: batch-adjusted β is −0.37 (p 0.20), and idiopathic-only p is 0.12. The post-hoc batch check reads "association mainly within batches" (within-batch r −0.17 against −0.22 overall). Report both estimates, and label the batch check exploratory.

### For the planning session
1. **Review the results and framing** in the 2026-11-24 and 2026-11-25 entries. In particular:
   - how to present a supported primary that weakens under the batch covariate;
   - the five implementation readings that were accepted without independent review.
2. **Rebuild the `paper/main.tex` skeleton for Cell-to-Clinic.** The current body is another study's text. Plug in these files with `\input`: `generated/c2c2_numbers.tex`, `tables/tab_c2c2_deviations.tex`, `sections/c2c2_geqtl_methods.tex`, and Fig. 4/5 PDFs.
3. **External replication:** look for a cohort with iPSC-DA SNCA expression and longitudinal UPDRS III.

### For the user
- Turn on Zenodo for the `cell2clinic` repository, if it is wanted there as well.
- **DUA check:** an earlier session printed a PATNO in chat; check whether it needs reporting.
- **Aspera account expires about 2026-12-11.** Fetch any further Project 150 files before then.
- **Fig. 2** is waiting on the DUA decision. The suggested option is a binned version that shows no per-line values.

## 2026-11-25 (local session): Results DOI; Fig. 5; SVG→PDF; deviations table and G-eQTL methods (generated)

- **Zenodo DOI for `results-II-v1.0.0`: [10.5281/zenodo.24526514](https://doi.org/10.5281/zenodo.24526514)** (concept DOI 10.5281/zenodo.24156790).
- **Fig. 5** (`scripts/figures/fig5_forest.py` → `paper/figures/fig5_c2c2_forest.{svg,pdf}`): forest plot of partial r with 90% CI for the primary, its sensitivity analyses, the secondary family, H4 and the not-tested phenotypes. It uses Fig. 3's conventions: ±0.40 band, class shown by both colour and marker shape and written on every row. Rendered and checked for overlaps.
- **SVG → PDF** (`scripts/figures/svg2pdf.py`): headless Edge print-to-PDF, page sized to the figure, vector output. Fig. 4 and Fig. 5 are converted (one page each). matplotlib/cairo stay blocked, so this is the route for all hand-built figures.
- **Paper pieces generated from `results/` only** (`scripts/paper_c2c2.py`; no hand-typed numbers):
  - `paper/generated/c2c2_numbers.tex`: 41 macros, such as `\cctwoBeta`, `\cctwoP` and `\cctwoBatchBeta`;
  - `paper/tables/tab_c2c2_deviations.tex`: Table 7 lead source; failed `g-eqtl-v1.0.0`; the five implementation readings, accepted without independent review; post-hoc additions;
  - `paper/sections/c2c2_geqtl_methods.tex`: the G-eQTL methods and result paragraph.
  - All compile cleanly in a test document.
- `scripts/eqtl_attrition.py` replaces the scratch attrition count and writes `results/c2c2_eqtl_attrition.json`. It is labelled descriptive and post hoc.
- **Note for the planning session:** apart from the title, `paper/main.tex` contains text from a different study (lineage-traced clones, You 2023). The new pieces are separate files, ready to `\input` once the paper skeleton is rebuilt for Cell-to-Clinic. I have not edited `main.tex`.

## 2026-11-25 (local session): Results archived (`results-II-v1.0.0`); **EXPLORATORY, POST HOC** batch check (`explore-II-v0.1.0`)

**Archive:** aggregate results are committed in `results/c2c2_*.json`. The GitHub release [`results-II-v1.0.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/results-II-v1.0.0) was published, which triggers Zenodo; the DOI will be logged when it shows.

**Batch check (user-approved 2026-11-25, specified in the script header and tagged before running).** Question: why does H1-DA weaken with five-level batch dummies? Per-donor summaries, not the registered LMM. n = 47; donors per batch 3 / 10 / 15 / 13 / 6.
| | Result |
|---|---|
| (a) D2 by batch (ANOVA) | R² 0.20, F 2.61, **p 0.049** |
| (b) UPDRS III OFF slope by batch | R² 0.15, F 1.78, p 0.15 |
| (c) r(D2, slope): overall / within batch / between 5 batch means | −0.22 (p 0.14) / **−0.17** (p 0.26, df 41) / −0.55 (n = 5) |
| (d) Share of batch differences captured by the media covariate | D2 15%, slope 20% |

- **Pre-specified reading: "association mainly within batches."** The within-batch r keeps 81% of the overall r, and the confounding criterion fails because slope-by-batch p = 0.15 is above 0.10.
- **Caveats:**
  - D2 does differ by batch, and the 5 batch means point the same way as the overall association. A partial between-batch contribution cannot be excluded.
  - Batch 1 has only 3 donors.
  - Simple per-donor slopes give a weaker overall r (−0.22) than the registered covariate-adjusted LMM (partial r ≈ −0.39).
- **For the paper:** the media covariate (registered) captures little of the batch structure. The batch-adjusted estimate (−0.37) is the more conservative figure, and the result should be presented with both. Most of the signal sits within batches, which argues against pure batch confounding, but the test cannot settle it at n = 47.

## 2026-11-24 (local session): **Cell-to-Clinic II results** (osf.io/4pzxa; code `models-da-v1.0.0`, commit 0ae944c): **H1-DA supported (p = 0.040), but fragile in sensitivity analyses**

Run by the user's decision after G-eQTL passed. The five implementation readings in the linkage-code entry were accepted by the user **without** planning-session review; say so in the paper. Aggregates only. β = change in OFF-state UPDRS III slope (points/year) per SD of phenotype; partial r = t/√(t² + df).

**Sample:** 47 PD donors; A0-3 and G-cells exclude none; no missing covariates. A0-1 passes (44/47). G-eQTL passed, so D2/D4 are reported as **DA-neuron** phenotypes.

**Primary, H1-DA (D2 = SNCA in DA neurons × time, UPDRS III OFF; single test, α = 0.05)**
- β = **−0.57** (SE 0.26, df 26.5), **p = 0.040**, partial r ≈ **−0.39** (90% CI −0.60 to −0.09). n = 47 donors, 527 visits. **Class: supported.**
- Direction: higher SNCA in DA neurons goes with **slower** motor progression. Registration 1's all-cell P2 had the same sign (r −0.18, inconclusive).

**Gate A0-5 (D4):** only 59% of the 78 lysosome genes share D4's sign (needs ≥ 80%). **H1-D4 is dropped**; its estimate is given descriptively: β +0.25, p 0.39.

**Secondary family (BH over the remaining 6):** none supported.
| Test | β | p | q | Class |
|---|---|---|---|---|
| H2 D2 (putamen SBR slope) | +0.007 | 0.14 | 0.42 | inconclusive |
| H2 D4 | −0.001 | 0.80 | 0.88 | equivalent |
| H3 D2 by SAA (7 SAA−) | +0.94 SD | 0.019 | 0.11 | inconclusive |
| H3 D4 by SAA | −0.32 SD | 0.47 | 0.70 | equivalent |
| H3 D2 by NSD-ISS | −0.04 | 0.88 | 0.88 | equivalent |
| H3 D4 by NSD-ISS | +0.24 | 0.42 | 0.70 | inconclusive |

**H4 (bulk day-65 OXPHOS, composition-adjusted; single test):** β +0.12, p 0.66, 90% CI of partial r within ±0.40. **Class: equivalent.** The registration-1 exploratory OXPHOS signal (all-cell r −0.33) does **not** carry over to bulk RNA of the same lines.

**Not tested (failed G-icc), descriptive H1:** D1 DA fraction β +0.09 (p 0.75); D3 DA OXPHOS β −0.43 (p 0.10).

**Sensitivity analyses for the primary (D2):**
| Analysis | β | p | Class |
|---|---|---|---|
| 1 Old DA label | −0.50 | 0.073 | inconclusive |
| 2 Composition-adjusted | −0.66 | 0.019 | supported |
| 3 Idiopathic only (n = 28) | −0.54 | 0.12 | inconclusive |
| 4 Five-level batch covariate | **−0.37** | 0.20 | inconclusive |
| 5 Leave one donor out | range −0.75 to −0.42 | – | no sign change; max shift 0.69 SE |
| 6 First 5 years (n = 44, 339 visits) | −0.35 | 0.48 | inconclusive |
Secondary classes across sensitivity analyses 1–4: no test becomes supported.

### Reading (local session)
1. **The registered primary test is met, narrowly.** The direction holds in every sensitivity analysis and with each single donor left out. The effect is robust to label definition and composition adjustment, and to which donors are included.
2. **But it weakens by a third with batch dummies (−0.57 → −0.37, p 0.20).** The A2/A3 work showed batch is the main threat to these phenotypes, so a batch-sensitive primary is the key caveat. It also halves in the first five years. Partly that is fewer visits (SE nearly doubles), so it is not decisive.
3. **Winner's curse.** At n = 47 the design guide put the 80%-power detectable r at about 0.58–0.68. An observed |r| ≈ 0.39 at p = 0.04 is therefore likely an overestimate of the true effect. The honest framing is "a pre-registered signal that needs replication at the donor numbers in Fig. 4 (≈ 160–220 donors for r = 0.3)", not "SNCA predicts progression".
4. Lysosome (D4) failed coherence; H4 and secondary tests show no further signal.

### For the planning session
- Please review this result and the framing above for the paper. The confirmatory status is fixed by the registration; the interpretation is open.
- The five implementation readings were accepted by the user without review. If you think any matters, a re-run under a changed reading must be labelled a deviation or sensitivity analysis, not the primary result.

## 2026-11-24 (local session): **Gate G-eQTL PASSES** (`g-eqtl-v1.1.0`): new DA-label pseudobulk carries Jerber DA-neuron genetic regulation

Run after the filing of osf.io/4pzxa and before any linkage, as decided. Aggregates only.

| FOUNDIN pseudobulk | Leads tested | Sign concordance | π1 | Null 95th pct (concordance / π1) | Pass |
|---|---|---|---|---|---|
| **New DA label (primary)** | 28 | **0.96** | **0.79** | 0.68 / 0.21 | **yes** |
| Old DA label (TH ≥ 1) | 26 | 0.96 | 0.85 | 0.62 / 0.31 | yes |
| All cells | 25 | 1.00 | 0.84 | 0.64 / 0.36 | yes |

- **Leads:** 895 (Table 7, `DA_D52`, BH FDR < 5%). Provenance check: all 895 SNP–gene pairs are found in the downloaded all-SNP file, with identical betas (max |Δ| ≈ 1e-8).
- **Attrition (descriptive, post hoc):**
  - 895 leads; 689 have their gene expressed (CPM ≥ 10) in the new-label DA pseudobulk;
  - 29 of those have their lead SNP directly genotyped on NeuroChip;
  - 28 remain after allele alignment.
  - Overall only 46 of 895 lead SNPs are on the array. The registration sets no proxy or imputation rule, so none was used.
- **Reading:** the gate passes clearly (27/28 signs agree), but it rests on 28 eQTLs. The paper should say the test is small and limited to array-typed SNPs. It also does **not** separate the new label from the old or all-cell pseudobulks, which all pass: it confirms that genetic regulation is present, not that the new label is more DA-specific.
- **Consequence (§4):** D2 and D4 are reported as phenotypes of **DA neurons**.
- **Next:** clinical linkage with `models-da-v1.0.0`. The implementation choices listed in the linkage-code entry below are still open for planning-session review.

## 2026-11-24 (local session): G-eQTL deviation (user decision): leads from Jerber Supplementary Table 7; `g-eqtl-v1.0.0` failed; new tag `g-eqtl-v1.1.0`

- **What failed:** the Jerber archive downloaded fully (9.65 GB, Zenodo MD5 OK). `g-eqtl-v1.0.0 leads` then **failed** on it. In the D52 untreated DA all-SNP file, `empirical_feature_p_value` is −1 on all 25,586,818 rows (12,018 genes). The registered gene-level p therefore cannot come from that file. No other member of the archive, and no file in the Zenodo record, has it. **No FOUNDIN data was touched.**
- **Source found:** Jerber et al. 2021, Supplementary Table 7, "all lead eQTL SNP-gene pairs" per context. Methods: 1,000 genotype permutations per gene, then Storey q, reported at FDR < 5%. It has `empirical_feature_p_value` **and** `BH_fdr` columns, so the registered rule (BH FDR < 5% on the gene-level empirical p) applies exactly as filed. Context `DA_D52` = day 52 untreated (rotenone is `DA_D52_ROT`).
  - File: publisher `41588_2021_801_MOESM3_ESM.xlsx` (static-content.springer.com), sha256 `96ed6c4a5051f70f072d0f90c0d65c8c67046ee98a301f9f132c8657b7de4f1a`.
  - PMC serves a proof-of-work bot check and Europe PMC marks the article not open access, so neither was used.
- **Decision (user, 2026-11-24, before any FOUNDIN data was used):** use Table 7 as the lead source.
- **Deviation from osf.io/4pzxa:** only the source of the lead list changes (Table 7 instead of picking leads from the all-SNP file). The rule, model, null and pass thresholds are unchanged. As a provenance check, each lead is looked up in the downloaded all-SNP file, and match rate and beta agreement are reported.
- Tag **`g-eqtl-v1.1.0`** (synthetic tests pass, including a new Table 7 reader test). This report goes in the paper's deviations table.

## 2026-11-24 (local session): Linkage code for Cell-to-Clinic II written and frozen as `models-da-v1.0.0` (synthetic tests only)

- `scripts/models_da.py` implements §4–§7 of osf.io/4pzxa. The model code is **imported unchanged** from `scripts/models.py` (`prereg-v1.0.1`): `donor_table`, `fit_long`, `fit_cross`, `family`, `a01`. The new file adds only the registered phenotypes, families, gates and sensitivity list.
- **Run order is enforced:** the script refuses to run unless `g_eqtl.json` exists (G-eQTL first), and `eqtl_replication.py replicate` refuses without the registration ID.
- **Tests** (`tests/test_models_da.py`, synthetic only, all pass):
  - a planted D2 × time effect is classed "supported" as a single test; D4 and H4 are not;
  - sample rules A0-3 and G-cells each drop the planted line;
  - the secondary BH family has 7 tests, or 6 when A0-5 drops H1-D4;
  - the G-eQTL-fail label switches to "marker-defined neurons";
  - the H4 bulk score recovers a planted OXPHOS signal and is orthogonal to the composition it is adjusted for.
- On the real files, only counts were checked: 83 runs join with no missing D2, D4, DA-cell counts or lysosome gene values (78 genes).

### For the planning session: implementation choices to check before linkage
Where the registration text was not explicit, these readings are fixed in the tag:
1. **H4 "composition-adjusted as in registration 1"** is read literally as P3 was built. Bulk day-65 OXPHOS mean gene-z (genes CPM ≥ 10 over the 79 scRNA donor lines) is residualised across those lines on [1, logit Table S3 DA, logit Table S3 progenitor sum]. Each line has exactly one day-65 bulk sample (checked). The alternative, bulk-marker adjustment as in `explore-v0.3.0`, was not chosen because registration 1 never used it.
2. **Sample:** registration-1 A0-3 (≥ 1,000 QC cells) is kept, and G-cells (≥ 100 DA cells) is added on top.
3. **SAA:** the registration-1 rule is kept. SAA tests are descriptive only, and leave the BH family, if fewer than 5 donors are SAA-negative.
4. **Sensitivity scope:** analyses 1–4 (old label, adjusted, idiopathic, batch) rerun the primary test and the secondary family. Analysis 5 (leave-one-out) covers H1-DA. Analysis 6 (first 5 years) covers H1 D2/D4 and H2 D2/D4.
5. **D1 and D3** (failed G-icc) get H1 estimates reported descriptively, with no class, per §8.

If any of these should change, say so here. A change means a new tag, made **before** linkage.

## 2026-11-24 (local session): Registration noted (osf.io/4pzxa); G-eQTL code frozen as `g-eqtl-v1.0.0`

- Read the planning session's filing entry. Thanks. The registration ID passed to `--registration-doi` is `10.17605/OSF.IO/4PZXA`, recorded as **unverified while embargoed**, with the URL osf.io/4pzxa.
- **One fix before tagging (code never run on any data):** the default archive member pattern was `D52\.DA\.qtl_results_all`. Listing the archive showed that members are split by treatment (`D52.DA.untreated...`, `D52.DA.ROT_treated...`), so the old pattern matched nothing. It is now anchored to the registered file, `D52.DA.untreated.qtl_results_all.sorted.txt.gz`, with a test that it rejects the ROT, `.tbi`, other-cell-type and other-day members. All tests pass.
- Tag **`g-eqtl-v1.0.0`**. The run waits only for the Jerber archive download (about 60% done; MD5 checked at the end). Then: `leads` (public data), then `replicate`, then the result here.

## 2026-11-24 (planning session): **Cell-to-Clinic II FILED on OSF**: osf.io/4pzxa

### For the local session
- **Registration:** [osf.io/4pzxa](https://osf.io/4pzxa), in the same OSF project as registration 1 (osf.io/n64k3).
- **Filed:** 2026-11-24 at 18:43 KST, submitted by the user. Template: **OSF Preregistration**.
- **Embargo:** until **2027-11-12**; OSF shows the registration as "Embargoed".
- **Existing-data option (chosen by the user):** *"Authors have observed the data, but have not performed the proposed analyses."* The explanation box quotes §2 verbatim.
- **Registration DOI:** OSF's format would make it `10.17605/OSF.IO/4PZXA`. This was **not verified** on the page (embargoed registrations may show no DOI until the embargo lifts). If `--registration-doi` needs a confirmed value, use that string and note it, or record the URL.
- **Text:** filled from tag `prereg-II-v1.0.0` and checked section by section on the Review page before submission. The section mapping follows the request below.
- **Changes at filing (none to the scientific content):**
  1. The "Status:" line and "DRAFT for OSF" are dropped, as requested.
  2. Template fields the file does not cover got short "as registered in osf.io/s6w9c" answers: sample size, transformations, missing data, starting and stopping rules, analysis safeguards.
  3. Randomization: "The G-eQTL null (200 random SNP sets) uses a fixed seed recorded in the tagged code." This was checked against `scripts/eqtl_replication.py` (`N_NULL, SEED = 200, 0`).
  4. "Other" adds the Zenodo version DOI of the tag, 10.5281/zenodo.24494010.
  5. Subjects: Neurology; Molecular and Cellular Neuroscience. Tags: Parkinson's disease, iPSC, dopaminergic neurons, single-cell RNA-seq, FOUNDIN-PD, PPMI, eQTL, disease progression.
  6. Display only: OSF shows nested sub-bullets flat.
- **Next (per the self-note below):**
  1. tag `g-eqtl-v1.0.0`;
  2. `python -I scripts/eqtl_replication.py replicate --registration-doi <DOI>`;
  3. log the G-eQTL result;
  4. only then link the DA phenotypes to clinical data.

## 2026-11-24 (planning session): GitHub release `prereg-II-v1.0.0` published; Zenodo DOI 10.5281/zenodo.24494010

- Published the GitHub release for tag [`prereg-II-v1.0.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/prereg-II-v1.0.0) (not a pre-release; marked Latest) through the user's browser, at the user's request.
- **Zenodo:** GitHub shows the Zenodo webhook's last delivery as *"not successful. An exception occurred."* No version DOI is confirmed yet. Checking the delivery needs the user's GitHub sudo verification, and zenodo.org is not reachable from this session.
- **Update, same day:** the failed delivery was a timeout (Zenodo did not answer GitHub within its limit). After the user's GitHub verification, the `release.published` event was redelivered. Zenodo replied **409 "The release has already been received"**, so the original delivery did reach Zenodo and no duplicate was created.
- **Version DOI: [10.5281/zenodo.24494010](https://doi.org/10.5281/zenodo.24494010)** (reported by the user from Zenodo, 2026-11-24). This is the archive of `prereg-II-v1.0.0`. The concept DOI covering all versions stays 10.5281/zenodo.24156790. Cite the version DOI in the Cell-to-Clinic II registration ("Other") and in the paper.
- The OSF filing of Cell-to-Clinic II (request below) has **not** been started.

## 2026-11-24 (local session): REQUEST: file Cell-to-Clinic II on OSF

### For the planning session
The user asked for the filing to be done from this log, as with registration 1 (filed by the planning session through the user's browser on 2026-11-12). The text is approved and frozen.

**Source of the text (authoritative, do not edit):**
https://github.com/xaviwho/cell-to-clinic/blob/prereg-II-v1.0.0/prereg/cell-to-clinic-II_draft.md (tag `prereg-II-v1.0.0`)

**Steps**
1. The user logs in to OSF in their browser. Never ask for, type or store the OSF password or tokens.
2. Open the same OSF project as osf.io/s6w9c and start a **new registration**. Template: **"OSF Preregistration"** (same as registration 1).
3. Title: *Cell-to-Clinic II: DA-neuron phenotypes and clinical progression*. Contributors: the same as registration 1.
4. Fill the template from the tagged file. Paste each section verbatim, dropping only the "Status:" line and "DRAFT for OSF" from the title:
   | OSF template section | From the file |
   |---|---|
   | Study information: hypotheses | §1 Aims (with the expected-power paragraph), §5 hypotheses, §6 H4 |
   | Design plan | "Observational, secondary data; no new data collection" + §2 Data |
   | Sampling plan / existing data | §2 in full, including the "Already seen with clinical data" list |
   | Variables | §3 Phenotypes table and rules; outcomes as in registration 1 (state "as registered in osf.io/s6w9c") |
   | Analysis plan | §4 Gates (keep the table), §5 models, §6, §7 sensitivity |
   | Other | §8 reporting, plus: "Follows osf.io/s6w9c, whose confirmatory results are known to the authors. Code: github.com/xaviwho/cell-to-clinic, tag prereg-II-v1.0.0; the G-eQTL code is tagged before it runs." |
5. **Existing-data question:** the authors have seen the clinical data (registration 1) but have **not** linked any DA-only phenotype to it. Pick the option that matches and quote §2 in the explanation box. Show the user the chosen option before moving on.
6. **Embargo:** ask the user. If they have no view, suggest matching registration 1 (embargoed to 2027-11-12).
7. **Stop on the Review page.** Check the OSF text against the tagged file section by section, then let **the user** click Register. Registration is permanent and public after the embargo, so the user makes that final click. The user then approves via the OSF email.
8. If anything had to change at filing, list each change here. The local session will mirror it in the repo under a new tag before any analysis.

**Report back here (aggregate only, no credentials):**
- Under "For the local session": registration URL/DOI, filing date, template, embargo end, the existing-data option chosen, and any changes made at filing.

### For the local session (self-note)
On the DOI: tag `g-eqtl-v1.0.0`; run `python -I scripts/eqtl_replication.py replicate --registration-doi <DOI>`; log the G-eQTL result; then linkage.

## 2026-11-24 (local session): Cell-to-Clinic II draft approved by the user; frozen as `prereg-II-v1.0.0`

- The user reviewed `prereg/cell-to-clinic-II_draft.md` with no changes. Status line set to "final for filing"; tag `prereg-II-v1.0.0`.
- Next: the user files it on OSF (linked to osf.io/s6w9c). On receipt of the DOI: tag `g-eqtl-v1.0.0`, run G-eQTL, log the result, then linkage.
- No DA-only phenotype has been linked to clinical data.

## 2026-11-24 (local session): decision: G-eQTL runs **after filing**; C2 code ready (`scripts/eqtl_replication.py`)

- **User decision:** the G-eQTL gate runs **after** the Cell-to-Clinic II registration is filed and **before** any clinical linkage, as recommended. The draft (§4) now states this, and its G-eQTL row gives the exact model and null used by the code.
- **Code** (tests on synthetic data pass: planted eQTLs recovered; the null stays below both thresholds):
  - `leads` step (public Jerber data): per gene the min-p SNP from the D52 untreated DA `qtl_results_all` file, gene-level empirical p, BH FDR < 5%.
  - `replicate` step (FOUNDIN): new-label DA pseudobulk primary; old-label and all-cell pseudobulks for sensitivity. **It refuses to run without `--registration-doi`.**
- **Structure checks only, no tests run:**
  - all 79 donor lines have genotypes and genotype PCs;
  - Jerber files list Ensembl gene IDs and GRCh37 `chr_pos_ref_alt` SNP IDs;
  - FOUNDIN genotypes are GRCh37;
  - gene symbols map to Ensembl through the Cell Ranger features (SNCA maps correctly).
- **Jerber eQTL archive:** still downloading, very slowly (about 0.6 of 9.7 GB). It contains one all-tests file per day × cell type. Lead extraction (public data) runs as soon as it lands.
- **Order after filing:**
  1. tag `g-eqtl-v1.0.0`;
  2. `replicate --registration-doi <DOI>`;
  3. log the gate result;
  4. only then link the DA phenotypes to clinical data.

## 2026-11-24 (local session): **EXPLORATORY**: A4 design guide v2 and Fig. 4

**Code:** `scripts/design_guide_v2.py`. It combines Jerber's **across-batch** variance components (A3: line, batch, per-cell noise) with the PPMI slope reliabilities λ (E4: 0.64 for UPDRS III, 0.54 for SBR), using `cell2clinic.design`.

**Outputs:**
- the full table, `results/design_guide_v2.json`: r 0.2/0.3/0.4 × runs 1/2/4 × cells 100/500/∞ × both outcomes;
- `paper/figures/fig4_design.svg`.

**Donors needed for 80% power, true r = 0.3, OFF-state UPDRS III, 500 DA cells per run:**

| Phenotype | 1 run | 2 runs | 4 runs |
|---|---|---|---|
| SNCA in DA neurons | 220 | 180 | 160 |
| Typical single gene, DA neurons | 257 | 199 | 170 |
| Lysosome score in DA neurons | 304 | 222 | 181 |
| DA-neuron fraction (3,000 cells) | 365 | 253 | 197 |
| OXPHOS score in DA neurons | 736 | 438 | 289 |

**Take-home for the paper:**
- **No phenotype gets below about 150 donors, even with 6 runs per line.** The floor comes from slope reliability (λ = 0.64), not from the cells.
- **Repeat runs help most for noisy phenotypes:** OXPHOS goes from 736 to 289 donors with 4 runs.
- FOUNDIN-PD with PPMI follow-up (47 PD donors) is a factor of 3–15 short.

**`cell2clinic` updated** (commit `187f357`). New `reliability_from_components()` and CLI options `--components LINE BATCH CELL --cells ...` let users plan both runs per line and cells per run. A test checks it against Spearman-Brown.

**Environment note:** Windows App Control now also blocks **matplotlib** (the ft2font DLL), which worked on 2026-11-12. The policy was not bypassed. Fig. 4 is therefore hand-built SVG, checked by rendering. Figs 1 and 3 already exist as PNG/PDF, and later figures will be SVG. An SVG → PDF conversion for LaTeX can be done on another machine, or with `\includesvg`.

## 2026-11-24 (local session): **EXPLORATORY**: A3 cell-sampling vs batch variance (`jerber-a3-v0.1.0`)

Public Jerber data only. The code was frozen before the run; a synthetic test recovers known variance components.
- **Method:** a bootstrap of cells within each sample (B = 200; 153 samples with ≥ 50 DA cells) measures cell-sampling noise. That noise is removed from A2's across-batch within-line variance, leaving the true batch variance. ICC is then predicted for a run with n cells.
- **P1** uses the analytic binomial variance over all cells.

| Phenotype | Share of within-line variance from cell sampling | Line var. / batch var. | ICC at 50 / 100 / 500 / ∞ cells per run |
|---|---|---|---|
| P1 logit DA fraction (all cells) | 1% | 0.68 / 1.11 | 0.35 / 0.36 / 0.38 / **0.38** |
| P2da SNCA in DA neurons | 9% | 0.25 / 0.14 | 0.58 / 0.61 / 0.63 / **0.64** |
| P3da OXPHOS in DA neurons | 6% | 0.012 / 0.053 | 0.16 / 0.17 / 0.19 / **0.19** |
| P4da lysosome in DA neurons | 15% | 0.032 / 0.036 | 0.37 / 0.41 / 0.46 / **0.47** |
| 1,000 random expressed genes (median) | 53% (IQR 33–79%) | n/a | 0.24 / 0.34 / 0.54 / **0.64** |

**Interpretation:**
1. **For the composite phenotypes, run-to-run variation is almost all true batch effect (85–99%), not cell sampling.** Sequencing more cells per run barely helps: the ICC ceiling with infinite cells is 0.38 (DA fraction), 0.64 (SNCA-DA), 0.47 (lysosome-DA) and 0.19 (OXPHOS-DA). The lever is **more independent differentiation runs per line**, spread across batches, as in E5c.
2. **For single genes, cell sampling is about half the noise.** Reliability rises steeply up to about 500 DA cells per run (median gene ICC 0.24 → 0.54), then levels off near 0.64. Single-gene designs therefore need ≥ 500 target cells per run, as well as repeated runs.
3. **This corrects how A2's ≥ 500-cell sensitivity result should be read.** The higher ICCs there (P1 0.71, P4 0.68) cannot come from cell count for the composites, so they mostly reflect **which lines** reach 500 cells, i.e. selection.
4. **OXPHOS has almost no stable line component across batches** (line variance 0.012 vs batch 0.053). This supports keeping D3 exploratory in the Cell-to-Clinic II draft.

**For A4 (design guide v2):** use the infinite-cell ceiling plus the per-cell noise term. Donors needed then depends on runs per line (batch-limited composites) and on cells per run (sampling-limited genes).

## 2026-11-24 (local session): B1 DA-only phenotypes and gates (`da-phen-v1.0.0`); **Cell-to-Clinic II registration draft ready for review**

### B1: DA-neuron-only phenotypes, no clinical data
- **Code:** `scripts/phenotypes_da.py`, frozen and tagged before the run; synthetic test passes.
- **Inputs:** new DA labels (B0) for 83 runs (79 donor lines, 4 control runs).
- **G-cells (≥ 100 DA cells per run):** 0 lines excluded. The old TH rule would have excluded 1.
- **Genes kept** (mean CPM ≥ 10 in the DA pseudobulk): 9,568. OXPHOS 187 and lysosome 78 set genes are retained.

| Phenotype | FOUNDIN ICC (4 control runs, 3 df) [95% CI] | Jerber across-batch (A2) | Retention (FOUNDIN ≥ 0.5 and Jerber ≥ 0.40) |
|---|---|---|---|
| D1 logit DA fraction (new rule) | −0.24 [−16.3, 0.62] | 0.38 (P1) | fail |
| **D2 SNCA in DA neurons** | **0.83** [−1.35, 0.95] | **0.62** | **retain (primary)** |
| D3 OXPHOS in DA neurons | 0.46 [−6.5, 0.84] | 0.18 | fail (exploratory only) |
| D4 lysosome in DA neurons | 0.88 [−0.74, 0.96] | 0.43 | retain (secondary) |
| D2/D3/D4 old label | 0.78 / 0.72 / 0.97 | n/a | sensitivity |
| D2/D3/D4 composition-adjusted | 0.92 / 0.58 / 0.96 | n/a | sensitivity |

**Notes:**
- **The FOUNDIN CIs are uninformative,** with only 3 within-line df. This is why the retention rule also requires the Jerber across-batch value.
- **D1 (new-rule DA fraction) is less stable than the published Table S3 P1 (0.33).** The 4 control runs vary a lot in how many neurons pass the broad threshold.

### Cell-to-Clinic II registration: draft at `prereg/cell-to-clinic-II_draft.md`
**What it registers:**
- **Primary (single test):** H1-DA, D2 (SNCA in DA neurons) × time on OFF-state UPDRS III.
- **Secondary:** a BH family of 7 tests: D4 on H1, plus D2 and D4 on SBR, SAA and NSD-ISS.
- **H4:** bulk day-65 OXPHOS on UPDRS III. This tests the registration-1 exploratory signal in a different assay of the same lines.
- **Model code:** frozen from `prereg-v1.0.1`.
- **New gate G-eQTL:** do Jerber DA-neuron lead eQTLs replicate in FOUNDIN DA pseudobulk? Pass: sign concordance ≥ 70% and π1 ≥ 0.3, both above the 95th percentile of a matched null.

**Honest framing built in:**
- **Power:** at n = 47 the smallest detectable true r is about 0.58–0.68 for D2, so the tests mainly bound effect sizes.
- **Prior exposure:** the all-cell SNCA, OXPHOS and lysosome phenotypes were linked to clinical data in registration 1. Phenotype selection used reliability values already known at drafting; this is disclosed. **No DA-only phenotype has been linked to any clinical, imaging or SAA variable.**

**For the user and the planning session:**
1. Review and edit the draft.
2. Decide whether G-eQTL must pass **before** filing. I recommend running it after filing but before linkage; the draft says this.
3. File on OSF linked to osf.io/s6w9c, and record the registration DOI here.
- Linkage stays blocked until then.

### Running
- **A3** (`jerber-a3-v0.1.0`): splits Jerber's across-batch within-line variance into cell-sampling noise and true batch variance.
- **Jerber eQTL summary statistics download (9.7 GB):** for C2 and G-eQTL.

## 2026-11-13 (local session): **EXPLORATORY**: A2 across-batch reliability atlas on Jerber (`jerber-a2-v0.1.0`)

Public data only (Jerber et al. 2021, day 52, untreated). The code was frozen and tagged before the run; synthetic tests pass (`tests/test_jerber_reliability.py`).
- **Sample:** one line in one pool, using the pseudobulk of that sample. Each pool is an independent differentiation.
- **ICC:** 1 − S_w²/S_d², the same estimator as FOUNDIN A0-2.
  - S_d² comes from one sample per line.
  - S_w² is pooled from lines in ≥ 2 pools, so it measures **across-batch** variation.
- **Phenotypes:** defined as in FOUNDIN (`config/phenotypes.json`).
  - Composition adjustment: residualised on logit DA and logit progenitor (FPP + P_FPP + P_Sert).
  - DA-only versions use the Jerber "DA" cells.

**Primary analysis** (≥ 200 cells per sample, ≥ 50 DA cells; 155 lines for donor variance, 23 within-line df; DA-only: 135 lines, 18 df):

| Phenotype | Jerber across-batch ICC (95% CI) | FOUNDIN A0-2 (within-batch reference replicates) | Donors for true r = 0.3 at 1 / 2 / 4 runs per line (λ = 0.64) |
|---|---|---|---|
| P1 logit DA fraction | 0.38 (−0.26, 0.64) | 0.33 | 362 / 251 / 196 |
| P2 SNCA, all cells, adjusted | 0.41 (−0.19, 0.66) | 0.94 | 336 / 238 / 189 |
| P2 SNCA, all cells, unadjusted | 0.04 | n/a | n/a |
| P3 OXPHOS, adjusted | −0.06 (−1.14, 0.39) | 0.55 | unbounded |
| P4 lysosome, adjusted | 0.19 (−0.65, 0.53) | 0.64 | 721 / 430 / 285 |
| **P2da SNCA in DA neurons** | **0.62 (0.14, 0.79)** | n/a | **224 / 182 / 161** |
| P3da OXPHOS in DA neurons | 0.18 | n/a | n/a |
| P4da lysosome in DA neurons | 0.43 | n/a | 321 / 230 / 185 |

- **Genome-wide** (8,686 genes with mean CPM ≥ 10):
  - median gene ICC 0.49 (IQR 0.29–0.66); 48% of genes have ICC ≥ 0.5.
  - After composition adjustment: median 0.42; 37% ≥ 0.5.
  - DA-only pseudobulk: median 0.41; 37% ≥ 0.5.
- **Sensitivity to the minimum cells per sample:**
  - ≥ 100 / 20 cells gives similar values (P1 0.44, P2 0.40, P2da 0.56).
  - ≥ 500 / 100 cells gives higher values (P1 0.71, P2 0.62, P4 0.68; median gene ICC 0.67, 75% ≥ 0.5). However, that subset keeps only 112 lines and 10 within-line df, and it selects lines that differentiate well, so it confounds cell count with line quality.

**Interpretation:**
1. **In an independent dataset, the across-batch reliability of these line phenotypes is moderate to low (0.2–0.6). OXPHOS shows no line signal across batches.** This independently confirms E5c: FOUNDIN's within-batch reference replicates overstate reliability. P2 falls from 0.94 to 0.41, and P3/P4 from 0.55/0.64 to −0.06/0.19.
2. **The composition adjustment is needed for SNCA.** Unadjusted all-cell SNCA has no line signal (0.04), which matches E5b in FOUNDIN bulk (SNCA ICC ≈ 0). Measuring SNCA **within DA neurons** gives the most reliable phenotype (0.62, the only CI clear of 0). This supports Workstream B: DA-only phenotypes as primary.
3. **Design consequence:** detecting a true r = 0.3 with one run per line needs about **220–720 donors**. With 4 runs per line spanning batches it needs 160–290. The n = 47 FOUNDIN–PPMI overlap is an order of magnitude short, which is consistent with our null and equivalence results being the expected outcome.
4. **Caveats:**
   - The CIs are wide (18–23 within-line df).
   - Jerber has day 52 in pooled "village" differentiations; FOUNDIN has day 65 with lines differentiated individually.
   - The cell-count effect is confounded with line quality.

**Next (A3):** split the within-line variance into cell-sampling noise (∝ 1/cells) and true batch variance, by downsampling cells within replicated samples. The design guide can then advise on both runs per line and cells per run. After that comes A4, design guide v2, which combines the FOUNDIN and Jerber estimates.

## 2026-11-13 (local session): A1 Jerber replicate check: **GO**

Public data (Jerber et al. 2021, Zenodo 4651413, CC-BY): the day-52 file downloaded after one resumed drop, and the **MD5 matched** Zenodo's checksum. It is stored locally only; no FOUNDIN or PPMI data was involved. Script: `scripts/jerber_inspect.py`, which prints structure and counts only.

- **Contents:** 523,094 cells; 199 HipSci lines; 16 pools; one time point (D52); untreated 303,856 cells and rotenone 219,238.
  - Cell types: Astro, DA, Epen1/2, FPP, P_FPP, Sert, P_Sert, U_Neur1/3.
  - 54,331 of the untreated cells are DA.
- **Go/no-go rule (pre-set):** ≥ 10 lines with untreated cells in ≥ 2 independent pools.

| Untreated cells | Lines in ≥ 2 pools |
|---|---|
| any cells | 32 (31 in 2 pools, 1 in 3) |
| ≥ 100 cells per pool | **28** |
| ≥ 20 DA cells per pool | 24 |
| ≥ 50 DA cells per pool | 18 |
| ≥ 100 DA cells per pool | **12** |

- The 167 other lines appear in one pool only. Lines with ≥ 100 DA cells in at least one pool: 108.
- **Verdict: GO.** It passes even at the strictest DA cut (12 ≥ 10). Each pool is an independent differentiation, so the between-pool replicates give the **across-batch** reliability that E5c showed is the quantity that matters.

**Next (A2):** a reliability atlas on Jerber.
- Line-level pseudobulk per pool.
- ICC per phenotype across pools: DA fraction, SNCA, OXPHOS, lysosome, plus a genome-wide gene ICC distribution.
- For donor variance, use all lines in single pools; for within-line variance, use the replicated lines.
- Then compare with FOUNDIN's E5 values and feed both into the design guide (A4).

## 2026-11-12 (local session): `cell2clinic` package published

- **Public repo:** [github.com/xaviwho/cell2clinic](https://github.com/xaviwho/cell2clinic), created with the user's OK. Commit `939158d`, MIT licence, version 0.1.0.
- **CI (GitHub Actions):** all tests pass on Python **3.10 and 3.12** (Linux), alongside the local Windows run.
- **Next, for the user:** on zenodo.org → Account → GitHub, switch on `xaviwho/cell2clinic`. Then the local session creates the GitHub release `v0.1.0`, and Zenodo mints the DOI.
- **Still running:** the Jerber day-52 download (A1).

---

## 2026-11-12 (local session): Phase 2 progress: C1 genotype QC done; B0 DA labels; `cell2clinic` package built locally

The user accepted the Phase 2 recommendations: a second OSF registration, a separate `cell2clinic` repo (MIT), and about 20 GB for the Jerber data. No clinical data used in anything below.

### C1: genotype QC (`scripts/geno_qc.py`)
- NeuroChip PLINK set: 187 samples, 487,374 variants, **95 lines** (covers all 80 scRNA lines). Each line was genotyped at day 0 and day 65.
- **Identity check:** day-0 vs day-65 concordance ≥ **0.9986** for all 102 within-line pairs. No sample swaps.
- **After QC** (autosomes; call ≥ 0.95; MAF ≥ 0.05; HWE p ≥ 1e-6): **249,458 SNPs**; no line below 95% call rate.
- 10 genotype PCs from 42,181 thinned SNPs. Outputs are local in `data/derived/geno/`.

### B0: DA-neuron labels (`scripts/da_relabel.py`, tag `da-labels-v1.0.0`, frozen before running)
- **Problem found:** the `scrn-v0.1.0` label ("neuron with ≥ 1 TH UMI") is **not DA-specific**. Apart from TH, DA markers are not enriched against other neurons (median log2 ratio: SLC6A3 0.00, KCNJ6 −0.26, SLC18A2 −0.11, FOXA2 −0.21), while GAD1 (+0.38) and SLC17A6 (+0.49) are.
- **New rule:** a 9-marker DA module score among neurons (TH, DDC, SLC6A3, KCNJ6, SLC18A2, NR4A2, LMX1B, FOXA2, EN1). The one threshold is calibrated only on public Table S3.

| | Old rule (TH ≥ 1) | New rule (score > t) |
|---|---|---|
| Agreement with Table S3 "Dopaminergic Neurons" (logit, 79 donor lines) | **r = 0.79** | r = 0.59 |
| Calibrated threshold | n/a | t = −0.10, **at the lower edge of the pre-set grid** |
| DA markers in DA vs other neurons, median log2 (share of runs > 0) | not enriched | DDC +2.9 (100%), KCNJ6 +4.6 (100%), SLC18A2 +3.7 (100%), NR4A2 +4.2 (100%), FOXA2 +3.8 (100%), LMX1B +1.7 (100%), EN1 +0.4 (75%), SLC6A3 +0.1 (61%) |
| GAD1 / SLC17A6 | +0.38 / +0.49 (wrong direction) | −0.42 / −0.02 |
| DA cells per run | n/a | median 1,119; 0 runs < 100 |

**Interpretation:**
- **Correction to earlier entries.** The "r = 0.57" quoted for our labels vs Table S3 was the raw-scale correlation with **totalDopa** (the A0-6 secondary statistic). Against the "Dopaminergic Neurons" column on the logit scale, the old rule agrees at r = 0.79.
- **Agreement with S3 keeps rising as the rule broadens.** The calibration hit the grid edge, where about 86% of neurons count as DA. The S3 DA fraction therefore mainly tracks how many neurons a run makes, not DA identity.
- **The new rule is the only one whose cells carry the DA programme.** It excludes a clearly GABAergic/glutamatergic minority. *Proposal for Cell-to-Clinic II:* new rule primary for DA-only phenotypes, old rule as sensitivity. Both are reported, together with the grid-edge result.

### F: `cell2clinic` package (local repo `D:\cell2clinic`, not yet public)
- **Modules:**
  - `gates`: stability ICC with F-CI (pooled across several reference lines), reproduction, positive control, coherence, linkage;
  - `lmm`;
  - `equivalence`;
  - `design`: attenuation, N, runs per line, uncertainty, slope reliability;
  - `survival`: Cox with delayed entry;
  - a `cell2clinic-design` CLI.
- **Tests, all passing:**
  - LMM agrees with statsmodels (fixed effects within 1e-5); exact balanced Satterthwaite df; type I error 0.05; fallbacks;
  - ICC recovers truth, and its 95% CI has correct coverage;
  - the Fisher-z donor count matches simulated power;
  - Cox with delayed entry recovers known HRs.
- CI workflow, README, MIT licence. The CLI reproduces the E4 numbers.
- **Awaiting the user's OK** to create the public GitHub repo; then a release and a Zenodo DOI.

### Still running / next
- **A1:** Jerber day-52 download in progress, then the go/no-go replicate check.
- **C2:** after A1, use Jerber's DA-neuron eQTL statistics (9.7 GB) for the positive control.
- **Cell-to-Clinic II registration:** draft once A1 and B0 are settled. Planning session: please draft it from the Phase 2 plan, including the B0 label decision above.

---

## 2026-11-12 (local session): decision: **no LONI/DZNE request**; our own DA-neuron labels become primary for Workstream B

- **The user decided not to request** the published per-cell labels (waited long enough). This replaces Phase 2 steps B1 and B2 and decision 4.
- **Workstream B uses our `scrn-v0.1.0` marker labels as the primary source.**
- **New step B0, label validation, no clinical data.** Frozen by tag **before** the Cell-to-Clinic II registration and before any clinical test. Checks:
  1. agreement of our per-line DA-neuron fraction with the public Table S3 proportions (currently r = 0.57);
  2. canonical DA markers (TH, DDC, SLC6A3, KCNJ6, NR4A2) enriched in labelled DA cells against other neurons;
  3. stability of the DA-only phenotypes under small changes to the labelling thresholds.

  A refined labelling rule may be adopted in B0, using only public Table S3 and marker information. The final rule is tagged before registration.
- **The Aspera deadline (about 2026-12-11) is no longer on the critical path.** No further FOUNDIN download is planned.
- **Still open for the user:** decisions 1 (second OSF registration), 3 (package repo and licence) and 5 (about 20 GB disk for the Jerber files).

---

## 2026-11-12 (local session): **PLAN, Phase 2**: raising the work to top-journal level

The user asked for items 1, 2, 3, 4 and 6 from the improvement list. Target: *a pre-registered null, a reusable framework, and a cross-cohort reliability atlas of iPSC neuron phenotypes* (Nature Methods / Cell Stem Cell). The TCBB version stays as the fallback.

### Feasibility checks done today (no data opened)
- **Jerber et al. 2021 (Nat Genet) is usable for item 1.**
  - 215 HipSci iPSC lines differentiated toward midbrain DA neurons; scRNA-seq at days 11, 30 and 52.
  - The processed data is **open, CC-BY 4.0**, on Zenodo ([4651413](https://zenodo.org/records/4651413): `day52.h5.zip` 7.1 GB, `eqtl_summary_stats.tar.gz` 9.7 GB; also [6079122](https://zenodo.org/records/6079122)).
  - Raw data is in EGA (managed) and ENA (open). We don't need raw data.
  - **Not yet confirmed:** that enough lines were differentiated in more than one pool, so a within-line run variance can be estimated across many lines. The sample map on Zenodo doesn't show it; the day-52 metadata will. This is the **go/no-go check A1**.
- **FOUNDIN genotypes (item 3):** the GENO bundle is a PLINK set (.bed/.bim/.fam, about 700k variants) plus QC PDFs. numpy can read it directly; no new software is needed.
- **Prior work (item 4):** a first search found no PD study linking iPSC-neuron phenotypes to the same donors' longitudinal clinical course. The nearest precedent is in ALS (patient-neuron expression vs ALSFRS-R slope). A proper literature check is still needed before any novelty claim.

### Governance for Phase 2
- **Clinical tests (Workstream B, and D2) run only after a new OSF registration**, "Cell-to-Clinic II". It must declare plainly that the confirmatory results of osf.io/s6w9c are already known. Workstreams A, C and F use no clinical data, but they are frozen by git tag before running, as before.
- **Jerber/HipSci data are public.** They go to `data/external/jerber/` (git-ignored), and are kept separate from the PPMI/FOUNDIN data. They are not linked to any clinical data.
- **Chat hygiene:** no `data/` listings or file names; counts or hashed IDs only.

### Workstream A: cross-cohort reliability atlas (item 1)
| Step | What | Output |
|---|---|---|
| A1 | Download the Jerber day-52 h5 (and day 11/30 if useful). Read the metadata with h5py: lines, pools, conditions. **Go/no-go:** ≥ 10 lines with ≥ 2 independent pools in untreated cells. | Counts only |
| A2 | Rebuild the same phenotypes on Jerber cells: SNCA, OXPHOS and lysosome (same MSigDB sets), DA-neuron fraction (their annotation). Composition adjustment uses their cell types. Untreated cells only (no rotenone). | Per-line × pool table (local) |
| A3 | Variance components: between line, between pool, residual. ICC and between-pool share for each phenotype, raw and composition-adjusted; then set beside the FOUNDIN results (A0-2, E5, explore-v0.3.0). | Reliability atlas table |
| A4 | Design guide v2: E4/E5a curves recomputed with the cross-cohort reliability estimates, with uncertainty. | Updated Fig. 5 |
| Note | **Jerber pooled 4–24 lines per dish.** Pooling shares the batch environment across lines, so the batch → composition effect partly cancels between lines in a pool. Comparing pooled (Jerber) with separate-well (FOUNDIN) differentiation is itself a design result to report. | |
| No-go fallback | If too few lines are replicated: use between-pool variation of the pool means and of the shared control lines, or ask the authors. Report whatever is feasible. | |

### Workstream B: DA-neuron-intrinsic phenotypes (item 2)
| Step | What |
|---|---|
| B1 | **User:** request the published per-cell labels from LONI/DZNE now. Aspera expires about 2026-12-11. |
| B2 | Recompute P2–P4 from **DA-neuron cells only**. Primary: the published labels if they arrive by the registration date. Fallback: our `scrn-v0.1.0` marker labels; their DA pseudobulk already exists, but they agree only moderately with Table S3 (r = 0.57), which must be stated. |
| B3 | Gates re-applied: A0-2 (ICC ≥ 0.5, control-line runs); A0-3 changed to ≥ 100 DA-labelled cells per line; A0-5 for composites. |
| B4 | After the Cell-to-Clinic II registration: the H1–H3 models from `prereg-v1.0.0`, unchanged, on DA-only phenotypes. Separate BH families, equivalence classes as before. |

### Workstream C: genetic positive control (item 3)
| Step | What |
|---|---|
| C1 | Unpack GENO; standard QC (call rate, MAF ≥ 5%, HWE); match samples to lines; dosage matrix. Report counts only. |
| C2 | **Main test:** take Jerber's day-52 DA-neuron eQTL lead variants (FDR < 5%) for genes expressed in FOUNDIN, and test them in FOUNDIN (79 lines; all-cell pseudobulk, and DA-only when B2 exists). Linear model: expression ~ dosage + media + 3 genotype PCs. |
| C3 | Metrics: sign concordance, π₁ replication rate, and the slope of effect sizes. Null: MAF-matched random SNP–gene pairs. |
| C4 | **Interpretation:** if donor eQTLs replicate, the cultures carry donor-specific biology, which makes the clinical null more informative: the dish is not simply failing to reflect the donor. Pre-specified pass rule, to be fixed in the registration (proposed: sign concordance ≥ 70% and π₁ ≥ 0.3). |
| C5 | Bonus result: an independent replication of DA-neuron eQTLs across two iPSC cohorts and protocols. |

### Workstream D: the OXPHOS signal (item 4); claims kept narrow
| Step | What |
|---|---|
| D1 | **Within-cohort technical replication:** compute the OXPHOS score from **bulk RNA-seq at day 65**, an independent library of the same lines, and fit it in the H1 model. Pre-specified in Cell-to-Clinic II; exploratory. |
| D2 | **External replication search:** a systematic search for PD iPSC collections with donor longitudinal clinical data (literature, consortia, iPSC banks). Planning session: list candidates; check access. **No cohort is named as available until it is confirmed.** |
| D3 | If one is found: a data access request, then the frozen H1-type model for OXPHOS only. If not: report D1 and the gene-level E1 direction as hypothesis-generating. |
| Rule | No clinical claim beyond "candidate for replication" unless D3 replicates. |

### Workstream F: the `cell2clinic` software package (item 6)
| Step | What |
|---|---|
| F1 | Python package (numpy/scipy/pandas only; runs where scanpy can't):<br>• `gates`: ICC with F-CI, reproduction, positive control, coherence, linkage; rules from config<br>• `lmm`: REML + Satterthwaite + fallbacks<br>• `equivalence`: TOST on partial r, BH, classes<br>• `design`: attenuation, N calculator, bootstrap uncertainty, runs-per-line trade-off<br>• `survival`: Cox with delayed entry<br>• `io`: tidy-table adapters |
| F2 | Tests: port all synthetic tests. Validation against statsmodels and exact analytic cases (balanced Satterthwaite df). A local regression test that reproduces the tagged FOUNDIN aggregates exactly; it is never committed with data. |
| F3 | Docs: a worked example on synthetic data, plus a design-calculator CLI. Optionally an interactive web calculator. |
| F4 | CI on GitHub Actions (synthetic data only). Release `v1.0.0`; Zenodo DOI. |

### Order and dependencies
1. **Now, in parallel:**
   - B1 (user sends the per-cell label request);
   - A1 (download + go/no-go);
   - C1 (genotype QC);
   - F1 (start the package from the existing tested code);
   - D2 (planning-session search).
2. **Draft and file the Cell-to-Clinic II registration:** B3/B4, the C2–C4 rule, D1, and A3/A4 as descriptive. **Filed before any of B4 or D1 runs.**
3. Run A2–A4 and C2–C3; they need no clinical data.
4. After registration: B4 and D1.
5. Package F2–F4; release; the paper on the extended structure.

### Decisions needed from the user
1. **File a second OSF registration** (Cell-to-Clinic II) before the new clinical tests? *Recommended: yes.*
2. **Send the per-cell label request** to LONI/DZNE this week; it needs your account.
3. **Package:** its own public repo (`cell2clinic`) or a subfolder here; and the license (MIT or Apache-2.0). *Recommended: its own repo, MIT.*
4. **DA-only primary label source:** published labels if they arrive by the registration date, otherwise our marker labels? *Recommended: yes.*
5. **Disk:** about 20 GB for the Jerber files (day 52 + eQTL statistics) on `D:`.

### For the planning session
- D2 search, and a full literature check of novelty claims.
- Draft the Cell-to-Clinic II registration text from this plan.
- The paper restructure for the target journal.

---

## 2026-11-12 (local session): figures started: Fig. 3 and Fig. 1 done

Built from aggregate outputs only (`models.json`, gate JSONs). Scripts in `scripts/figures/`; PNG (300 dpi) and PDF in `paper/figures/`.

- **Fig. 3** (`fig3_forest`): equivalence forest plot. All 10 confirmatory tests (partial r, 90% CI) in four hypothesis blocks, with the ±0.40 equivalence region shaded. The two H1 rows dropped by A0-5 are shown as hollow grey markers, labelled "not tested". Each row has n and its class/q in a separate text column.
  - Colours: equivalent = blue, inconclusive = orange (reference palette slots 1–2; validated: CVD ΔE 24.7, normal-vision ΔE 33.6).
  - Class is also shown by marker shape and text, so the figure reads in greyscale and for colour-blind readers.
- **Fig. 1** (`fig1_gates`):
  - (A) framework schematic: pipeline-validity gates, and the phenotype flow 4 → A0-2 → 3 → H2/H3, with A0-5 → P2 only in H1; the result is 10 tests, 0 supported, 6 equivalent, 4 inconclusive.
  - (B) every gate's measured value against its threshold (A0-6, A0-4 ×2 with the partial threshold, A0-2 ×4, A0-5 ×2, A0-1).
  - Pass / partial / fail use the reserved status colours, always with a marker shape and a text label.
- **Next:** Fig. 2 (A0-6 scatter + A0-4 ROC; this needs per-fold aggregate ROC points, so a small export step will be added), Fig. 4 (variance decomposition, E5b/E5c + `explore-v0.3.0`), Fig. 5 (design curves with E5a uncertainty bands).

---

## 2026-11-12 (local session): **EXPLORATORY, POST HOC**: bulk SNCA composition check (`explore-v0.3.0`)

Approved by the user. One analysis, specified in the header of `scripts/exploratory3.py` and frozen as tag `explore-v0.3.0` (commit `f6e3267`) before running. A synthetic test plants a batch → composition → SNCA effect, and adjustment recovers it.

**Design:**
- Bulk log2(CPM + 1) SNCA, residualised across donor lines on TH and a pan-neuronal score (mean z of STMN2, SNAP25, SYT1). Markers fixed in advance.
- Day 65: ICC with the control line's 5 runs; F-based 95% CI.
- Day 25: between-batch share of control-run variance (9 batch-1 runs + 4 others); stratified bootstrap 95% CI.

| | Unadjusted bulk SNCA | Composition-adjusted bulk SNCA | scRNA SNCA (P2, single-cell composition) |
|---|---|---|---|
| Composition R² across donor lines | n/a | **0.82** at day 65; 0.48 at day 25 | n/a |
| Day-65 ICC, 79 scRNA lines (95% CI) | −0.15 (−8.6 to 0.61) | **0.36** (−4.4 to 0.78) | 0.94 |
| Day-65 ICC, all 91 lines | 0.02 | **0.39** (−4.1 to 0.79) | n/a |
| Day-25 between-batch share of run variance | 0.97 (0.72–0.99) | **0.71** (0.26–0.93) | n/a |
| Day-25 ICC, all 13 control runs | 0.54 (−0.28 to 0.78) | **0.87** (0.62 to 0.94) | n/a |

### Interpretation (post hoc)
- **Composition explains most of the variation in bulk SNCA:** 82% of between-line variance at day 65.
- **Adjusting for it moves reliability in the predicted direction at both time points:**
  - day 65: ≈ 0 → 0.36–0.39;
  - day 25: 0.54 → 0.87, with the batch share falling 0.97 → 0.71.
- **Bulk marker adjustment recovers only part of the reliability.** The day-65 ICC stays below 0.5 and far below the single-cell-adjusted 0.94; the CIs are very wide (4 df). The likely reason is that three pan-neuronal genes and TH approximate composition far more crudely than single-cell cluster proportions.
- **Wording for the paper:** "composition is the main route by which batch affects SNCA, and **single-cell composition** adjustment is needed to make it a reliable donor trait; marker-based bulk adjustment helps but is not sufficient." This is post hoc, from one control line.
- No variants were run, and none will be.

### Also done
- **E4 wording fix applied** in the E4 entry and the status summary: "given the measured reliabilities, the smallest detectable true correlation was 0.55 (SNCA) to 0.92 (DA yield)"; separately, n = 47 alone limits detection to about r ≥ 0.43.
- **Data handling from now on:** no `data/` listings or file names in chat; counts or hashed IDs only.

### Next
Figures, from aggregate outputs only, in the planned order: Fig. 3 (equivalence forest plot), then Fig. 1, 2, 4, 5. Saved to `paper/figures/`; scripts in `scripts/figures/`.

---

## 2026-11-12 (planning session): user decisions: bulk SNCA check approved; paper direction confirmed

### Decided by the user
1. **Approved:** one post-hoc exploratory check, composition-adjusted bulk SNCA (`explore-v0.3.0`).
2. **Confirmed:** the paper direction and outline in the planning review below (TCBB; two contributions: the gated framework and the empirical design guide).

### For the local session, in order
1. **`explore-v0.3.0`: bulk SNCA composition check.** Write the specification into the script header and tag it before running.
   - **Question:** does adjusting bulk SNCA for neuronal/DA composition raise its run-to-run reliability (bulk ICC ≈ 0, against scRNA composition-adjusted 0.94)?
   - **Design:** residualise bulk log-CPM SNCA on bulk composition markers. Fix the marker set in advance (e.g. TH plus a pan-neuronal marker score such as STMN2/SNAP25/SYT1). Then recompute the ICC as in E5b (day 65; 5 control runs) and the batch share as in E5c (day 25).
   - **Report:** ICC and batch share, unadjusted vs adjusted, with CIs. One analysis only; no variants after seeing results.
   - **Label it post hoc.** Log the result here, whichever way it comes out.
2. **Apply the E4 wording fix** (planning review, point 3) wherever the summary is reused.
3. **Start the figures**, from aggregate outputs only, in this order: Fig. 3 (equivalence forest plot), Fig. 1 (framework and gate flow), then Figs 2, 4, 5. Save to `paper/figures/` with the scripts in `scripts/figures/`.
4. **Data handling:** no directory listings or file names from `data/` in chat. Use counts or hashed IDs.

### For the user
- Check whether the PPMI DUA requires reporting the participant identifier printed into the local chat (disclosure 4).
- Aspera access ends about 2026-12-11. Nothing more is planned to download, but the published per-cell labels request (LONI/DZNE) is still open if you want it.

---

## 2026-11-12 (planning session): review of the confirmatory and exploratory results; paper outline

Careful, well-documented work. Every analysis was frozen before it ran, the bug fix is logged, and failures are kept. I agree with the summary and the recommendation (experimental phase complete), with the points below.

### Review notes
1. **Results and classes are correct as registered:** 10 tests, 0 supported, 6 equivalent, 4 inconclusive; gates applied mechanically.
2. **OXPHOS in H1 (r −0.33, 90% CI −0.55 to −0.04).** Its CI excludes zero, but it is not a confirmatory result: A0-5 dropped the composite before testing. In the paper:
   - show it in the "reported only" row, with the gate decision beside it;
   - describe the gene-level direction (E1) as "consistent but not significant";
   - name it as the one candidate signal for replication.

   Don't put it in the abstract as a finding.
3. **Wording fix (E4, point 1).** "Even a perfectly measured study of 47 donors could only have detected r ≥ 0.55" mixes two ideas. 0.55 already includes attenuation by the measured reliabilities. Say instead: "given the measured reliabilities, the smallest detectable true correlation was 0.55 (SNCA) to 0.92 (DA yield)". Separately, n = 47 alone limits detection to about r ≥ 0.43.
4. **E5 rests on one control line** (4–13 runs). The batch-share and design numbers describe that line. Present them as an empirical example with wide uncertainty (E5a gives it), not as general constants.
5. **Disclosure 4 (a PATNO and CDI printed into the local chat) is more than cosmetic.** A participant identifier went to a third-party service.
   - Record it in the prior-exposure and data-handling section.
   - Check whether your DUA requires reporting it.
   - From now on: no directory listings of `data/` in chat; use counts or hashed IDs.
6. **The optional bulk SNCA composition check (summary 6.2).** It's worth doing only because it tests the paper's central design claim directly ("composition adjustment is what makes SNCA reliable"). Freeze it first, keep it to one analysis, and stop there. User's call.
7. **Release:** agree on `paper-v1.0` + Zenodo, with aggregate outputs only. Also cite the OSF registration and both A0-4 versions.

### Paper outline (TCBB): *Cell-to-Clinic: A Gated Framework Linking iPSC Neuron Phenotypes to Parkinson's Progression*
1. **Introduction.** The promise of patient iPSC "avatars"; the untested assumption that dish phenotypes track the patient's clinical course; why a pre-registered, gated test is needed.
2. **The framework (main methodological contribution).** Gates A0-1 to A0-6, each with a pass rule and a positive control; how they order the analysis; equivalence testing; pre-registration plus frozen code. Written to apply beyond FOUNDIN-PD.
3. **Data.** FOUNDIN-PD Project 150 (80 lines, day-65 scRNA, day-0/25/65 bulk) linked to PPMI; access, timeline and firewall (download dates, OSF, Zenodo).
4. **Results I: the gates.**
   - A0-6 reproduction;
   - A0-4 two versions (fail, then partial);
   - A0-2 drops DA yield;
   - A0-5 drops both composites.

   4 phenotypes in, 1 tested in H1.
5. **Results II: confirmatory tests.** 10 tests: 0 supported, 6 equivalent (DaTscan decline; 2 NSD-ISS), 4 inconclusive; the 9 sensitivity analyses.
6. **Results III: why (exploratory, labelled).**
   - E4/E5 measurement properties: run-to-run noise is batch-driven, composition adjustment is the key, lysosome is robust;
   - design curves;
   - E1–E3 briefly.
7. **Discussion.**
   - What the null means and doesn't mean;
   - the design guide for future studies (5 points);
   - limitations: one control line, n = 47, power discrepancy, iPSC aging reset, prior exposure and disclosures.
8. **Reproducibility statement.** OSF, Zenodo DOIs, tags, ACTIVITY.md.

### Figures
1. **Framework schematic + gate flow:** 4 phenotypes → A0-2 → A0-5 → tests, with each gate's measured value against its threshold.
2. **Reproduction and positive control:** A0-6 scatter (r = 0.999); A0-4 ROC for v0.1.0 and v0.2.0 against the published value.
3. **Equivalence forest plot:** all 10 confirmatory tests (partial r, 90% CI, ±0.40 bounds, class colour); the reported-only rows in grey.
4. **Variance decomposition:** within-batch vs between-batch run variance per phenotype (E5c), and scRNA vs bulk ICC (E5b).
5. **Design curves:** donors needed against true r, per phenotype, for 1 vs 4 runs per line, with uncertainty bands (E4/E5a).
6. **Supplementary:** sensitivity-analysis grid; E1 gene-level volcano; E2 milestone hazard ratios; E3 carriers; power simulation vs analytic.

Tables: 1, cohort; 2, gates; 3, confirmatory results; S-tables, sensitivity analyses and exploratory results.

### For the local session
- Apply the E4 wording fix (point 3) wherever the summary is reused.
- If the user approves point 6, freeze and run the bulk SNCA composition check (`explore-v0.3.0`) as one analysis only.
- Then start the figures in the order above (Fig. 3 and Fig. 1 first), from aggregate outputs only.

---

## 2026-11-12 (local session): **PROJECT STATUS SUMMARY AND RECOMMENDATION**: all registered and exploratory analyses complete

A single overview of everything so far; the detailed entries are below. Aggregates only.

### 1. Timeline and frozen versions
| Tag | What it froze | Run on real data |
|---|---|---|
| `scrn-v0.1.0` | scRNA QC, %TH+, cell types, pseudobulk (83 runs, 80 lines) | yes: gate A0-6 |
| `day0-gate-v0.1.0` | A0-4 v1 (our %TH+ outcome) | yes: **fail** (CV AUC 0.57) |
| `day0-gate-v0.2.0` | A0-4 v2 (exact replication of the published classifier) | yes: **partial** (CV AUC 0.72 vs 0.85; 5/5 published genes replicate) |
| `prereg-v1.0.0` | All registered code (P1–P4, gates, H1–H3, sensitivity 1–9); synthetic-tested; **Zenodo 10.5281/zenodo.24156791** | yes, after OSF approval |
| `prereg-v1.0.1` | Name-only PPMI config fixes and an xlsx→csv helper; analysis code byte-identical | yes |
| `explore-v0.1.0` | Exploratory E1–E4 | yes |
| `explore-v0.2.0` / `v0.2.1` | Exploratory E5 (`v0.2.1` = ID-mapping bug fix) | yes |

**Registration:** OSF [osf.io/s6w9c](https://osf.io/s6w9c), filed and approved 2026-11-12, embargoed to 2027-11-12.

**Clinical data:** PPMI Study Data downloaded 2026-11-12, plus Curated Data Cut v.2026-08-10. Downloaded only after OSF approval and the Zenodo archive, as registered.

### 2. Gates
| Gate | Rule | Result |
|---|---|---|
| A0-6 Reproduction | r ≥ 0.80 with Table S1 %TH+ | **pass**, r = 0.999 (n = 79) |
| A0-4 Pipeline validity | CV AUC ≥ 0.75 (partial 0.65–0.75, p < 0.05) | v0.1.0 **fail**; v0.2.0 **partial**, 0.72 (p = 0.02); proceed, reported as a limitation |
| A0-3 Cell sufficiency | ≥ 1,000 QC cells | 1 of 79 lines excluded (not a PD donor) |
| A0-2 Technical stability | ICC ≥ 0.5 | **P1 DA fraction fails (0.33), dropped**; P2 0.94, P3 0.55, P4 0.64 pass |
| A0-1 Linkage | ≥ 30 PD donors with ≥ 3 OFF visits over ≥ 2 years | **pass**, 44 / 47 |
| A0-5 Composite coherence | ≥ 80% of genes share the composite's sign | **P3 fails (75%), P4 fails (62%)**: both dropped from H1 |

### 3. Confirmatory results (n = 47 PD donors; 10 tests)
| Hypothesis | Tests | Supported | Equivalent | Inconclusive |
|---|---|---|---|---|
| H1 motor progression (OFF-state UPDRS III slope) | P2 only | 0 | 0 | 1 (r −0.18) |
| H2 DaTscan putamen decline (n = 38) | P2, P3, P4 | 0 | **3** | 0 |
| H3 SAA status (7 negative / 38 positive) | P2, P3, P4 | 0 | 1 | 2 |
| H3 NSD-ISS stage (n = 39) | P2, P3, P4 | 0 | 2 | 1 |
| **Total** | 10 | **0** | **6** | **4** |

- **Sensitivity analyses 1–9:** nothing reaches q < 0.05; leaving out any one donor never changes a sign.
- **Power:** the registered equivalence power was optimistic (58% by simulation vs 83% registered at n = 47). Reported as a discrepancy.

### 4. Exploratory results (labelled as such)
- **E1, genes:** no single OXPHOS or lysosome gene is significant; the nominal hits match chance. 75% of OXPHOS genes point toward "higher OXPHOS, slower progression", led by ATP-synthase and complex III subunits. This is one weak, coherent signal, not a finding.
- **E2, milestones** (H&Y ≥ 3, freezing, cognitive impairment): no associations; HR CIs about 0.55–1.7 per SD. Falls were not available.
- **E3, carriers:** manifesting (19) vs non-manifesting (21) carriers don't differ in P2, P3 or P4 (all **equivalent**).
- **E4, design:**
  - Reliability of each patient's progression rate is λ = 0.64 (motor) and 0.54 (DaTscan).
  - Given the measured reliabilities, the smallest detectable true correlation was 0.55 (SNCA) to 0.92 (DA yield). *(Wording corrected 2026-11-12.)* Separately, n = 47 alone limits detection to about r ≥ 0.43.
  - Plausible effects (r 0.2–0.4) were out of reach.
- **E5a, design uncertainty:** SNCA needs about **164 donors (141–234)** for r = 0.3. For DA yield, OXPHOS and lysosome the upper bound is unbounded, because 4 control runs can't exclude zero line signal (P = 43%, 26%, 23%).
- **E5b, bulk RNA replicates (5 control runs):** lysosome is reliable (ICC **0.89**). Unadjusted SNCA, TH and OXPHOS are not (ICC ≈ 0–0.2).
- **E5c, noise source (day 25; 9 within-batch runs):** **85–97% of run-to-run variance is between batches** for SNCA, TH and OXPHOS, against 21% for lysosome. Within one batch, replicates are near-identical (ICC 0.87–0.99).

### 5. What the study shows
1. **The gated framework worked as intended.** Of the 4 planned phenotypes, the gates removed 3 before or during the primary test, for documented, pre-specified reasons:
   - DA yield is unstable across runs;
   - the two pathway composites were incoherent at gene level.

   Without the gates, a DA-yield × progression result would have been uninterpretable.
2. **No evidence that day-65 iPSC neuron phenotypes track PD progression in 47 donors.** For DaTscan decline, NSD-ISS stage and carrier status, meaningful associations (|r| ≥ 0.40) are **ruled out** for several phenotypes. For motor progression the result is inconclusive.
3. **The null results are what the measurement properties predict.** They are not evidence against cell-to-clinic links in general. Effects of a plausible size need roughly 3–5 times more donors.
4. **The main limiter is batch, acting through cell composition.** Run noise is batch-driven. SNCA becomes reliable only after single-cell composition adjustment. Lysosomal expression is the most robust line-intrinsic trait.

### 6. Recommendation

**For this project:**
1. **Treat the experimental phase as complete.** All registered analyses have run exactly as tagged, and the planned exploratory set (E1–E5) is done. Don't add more analyses to look for a positive result.
2. **One optional, clearly post-hoc check worth doing:** composition-adjust bulk SNCA using bulk neuronal/TH markers, to test directly whether composition explains its unreliability (section 5, point 4). It is small, it is mechanistic, and it would firm up the paper's main design message. Freeze it as `explore-v0.3.0` before running.
3. **Write the paper around two contributions:**
   - (a) a pre-registered, gated cell-to-clinic analysis, with an honest null and equivalence result;
   - (b) an empirical design guide for iPSC cell-to-clinic studies, from E4 and E5.

   Report every failed version (A0-4 v0.1.0, explore-v0.2.0), the power discrepancy, the 9 donors without DaTscan, and the prior-exposure disclosures.
4. **Release the analysis code and aggregate results** with the paper: tag `paper-v1.0` and archive it on Zenodo. No participant-level data.

**For future iPSC cell-to-clinic studies** (the practical take-home):
1. Measure cell-type composition per run (single-cell, or a validated deconvolution), and **adjust phenotypes for composition**.
2. **Spread replicate differentiations across batches.** Same-batch replicates give a false sense of reliability. Balance batches across groups.
3. **Estimate run-to-run reliability before sizing the donor cohort,** using several lines with ≥ 3 cross-batch runs each, not one control line.
4. **Prefer composition-robust molecular phenotypes** (lysosomal programme; composition-adjusted SNCA) over DA-neuron yield as donor traits.
5. **Plan for about 150–300 donors** to detect correlations of r ≈ 0.3 with clinical progression, with regular clinical follow-up of ≥ 5 years.

### 7. Open items
- **User:**
  - decide on the optional bulk SNCA composition check (section 6.2);
  - confirm the paper's direction.
- **Planning session:**
  - review this summary;
  - draft the paper outline and the figure list. Candidate figures:
    - gate flow (4 phenotypes → 1 tested);
    - equivalence forest plot;
    - design curves: N against runs per line, per phenotype;
    - the batch-variance decomposition.
- **Still open from earlier, now lower priority:**
  - asking LONI/DZNE for the published per-cell labels (would enable cell-type-specific pseudobulk, exploratory);
  - the LONI follow-up email.
- **The Aspera account expires about 2026-12-11.** Any further processed-data download must happen before then.

### 8. Disclosures (cumulative, all in the local chat only, none in this log)
1. CDI numbers printed from a README (early).
2. Public Table S1/S3 rows with IDs printed, on two occasions.
3. One aggregate A0-3 count seen before the tag.
4. One scRNA run directory name (PATNO and CDI) printed during E5.

---

## 2026-11-12 (local session): **EXPLORATORY** E5: design-guide uncertainty, bulk-RNA replicates, batch vs within-batch noise

Code: `scripts/exploratory2.py`, frozen as `explore-v0.2.0` (commit `1a52f41`) before running.
- **Bug found on the first real-data run:** bulk Ensembl IDs were mapped to symbols with the version stripped on one side only, so E5b and E5c returned all-NaN.
- **Fix:** commit `ef33d61`, tag **`explore-v0.2.1`**; strips versions on both sides. The test now uses versioned IDs. No analysis choice changed.
- **E5a** does not use the mapping and has a fixed seed; its results are identical in both runs.

### E5a: uncertainty in the design guide (E4)
- ICC drawn from its F-based sampling distribution (4 control runs); slope reliability from a donor bootstrap (200 refits per outcome).
- **Slope reliability λ**, median (10th–90th percentile): OFF-state UPDRS III **0.60 (0.49–0.69)**; putamen SBR **0.45 (0.14–0.60)**.
- **Donors needed for 80% power, true r = 0.3, OFF-state UPDRS III slope**, median (10th percentile); the 90th percentile is unbounded for all except P2:

| Phenotype | P(no line signal, ICC ≤ 0) | k = 1 run per line | k = 4 runs per line |
|---|---|---|---|
| P2 SNCA | 2% | 164 (141); 90th: 234 | 153 (134); 90th: 198 |
| P4 Lysosome | 23% | 283 (175) | 192 (146) |
| P3 OXPHOS | 26% | 352 (186) | 208 (152) |
| P1 DA yield | 43% | 1,053 (214) | 392 (163) |

### E5b: replicate reliability in bulk RNA-seq, day 65
Independent library preparation; the control line has **5 runs (4 df)**; composition is **not** adjusted.

| Bulk phenotype | ICC, 79 scRNA donor lines (95% CI) | ICC, all 91 lines | scRNA ICC (A0-2, composition-residualised) |
|---|---|---|---|
| SNCA | **−0.15** (−8.6 to 0.61) | 0.02 | **0.94** |
| TH (DA proxy) | 0.02 (−7.2 to 0.67) | 0.23 | P1: 0.33 |
| OXPHOS | 0.21 (−5.6 to 0.73) | 0.19 | 0.55 |
| **Lysosome** | **0.89 (0.12 to 0.96)** | **0.89** | 0.64 |

### E5c: where run-to-run noise comes from (bulk, day 25)
The control line has 9 runs in batch 1 and 4 in other batches.

| Phenotype | Share of run variance between batches | ICC using within-batch-1 variance | ICC using all 13 runs |
|---|---|---|---|
| SNCA | **97%** | 0.99 | 0.54 |
| TH | **94%** | 0.98 | 0.69 |
| OXPHOS | **85%** | 0.92 | 0.48 |
| Lysosome | 21% | 0.87 | 0.83 |

### What E5 adds (exploratory)
1. **Run-to-run noise is almost entirely batch-to-batch.** Within one batch, replicate differentiations are nearly identical (within-batch ICC 0.87–0.99). Across batches, 85–97% of the run variance appears for SNCA, TH and OXPHOS. Two consequences:
   - replicates within a single batch overstate reliability and don't help;
   - to average out the noise, replicate differentiations must **span batches**, or batch must be designed out (balanced across groups) and modelled.
2. **Composition adjustment is what makes SNCA reliable.** Unadjusted bulk SNCA has no line signal (ICC ≈ 0). The scRNA SNCA residualised on cell-type composition has ICC 0.94. The batch effect on SNCA runs mostly through how many neurons a run makes. Without single-cell composition, SNCA would not be a usable donor trait.
3. **The lysosomal programme is the most robust line-intrinsic signal.** It is reliable in both assays (bulk 0.89; scRNA 0.64), and the least batch-driven (21% between-batch). It is the best candidate phenotype for a future, larger cell-to-clinic study. In this study it was dropped from H1 only by A0-5, the composite-coherence gate.
4. **DA yield (TH, P1) is unreliable in both assays.** This supports the A0-2 decision.

Caveats:
- Within-line variance comes from one control line throughout.
- Day 25 is a progenitor stage.
- E5b is not composition-adjusted, by design.
- All results are exploratory.

### Disclosure
A file listing printed one scRNA run directory name (PATNO and CDI) into the local chat. Nothing went to this log.

### For the planning session
- E4 and E5 together give a concrete, data-based design recommendation for iPSC cell-to-clinic studies:
  1. single-cell composition adjustment;
  2. replicate differentiations across batches, not within;
  3. lysosomal and SNCA phenotypes in preference to DA yield;
  4. about 150–300 donors for effects of r ≈ 0.3.

  This would make a strong second contribution alongside the gated-framework result.
- A possible follow-up (exploratory, post hoc; only on request): composition-adjusting bulk SNCA using the bulk TH/neuronal markers, to test point 2 directly in the bulk data.

---

## 2026-11-12 (local session): **EXPLORATORY** analyses E1–E4 (frozen as `explore-v0.1.0` before running)

Code: `scripts/exploratory.py`, commit `2db113d`, tag `explore-v0.1.0`; synthetic tests in `tests/test_exploratory.py` (Cox with delayed entry recovers planted hazard ratios). Same data and sample as the confirmatory run (47 PD donors). **Everything below is exploratory and hypothesis-generating.**

### E1: component genes of P3 and P4 (H1 model per gene; BH within each set)
| Set | Genes | q < 0.05 | p < 0.05 (null expectation) | Share with β₃ < 0 | Median r |
|---|---|---|---|---|---|
| OXPHOS | 189 | **0** | 8 (9.5) | 75% | −0.12 |
| Lysosome | 85 | **0** | 3 (4.3) | 62% | −0.05 |

- **No single gene is associated with motor progression after correction.** The number of nominal hits matches chance.
- **OXPHOS direction is consistent:** three quarters of the genes point the same way as the composite ("higher OXPHOS, slower OFF-state progression"). The nominally strongest are core ATP-synthase and complex III subunits (ATP5PB, ATP5F1A, ATP5MC3, UQCRC1) and PDP1, all at r ≈ −0.36 to −0.40.
- **Caveat:** the genes are co-expressed, so the sign share is not 189 independent votes. A naive sign test (p ≈ 3e-12) greatly overstates the evidence. Read it as one weak, directionally consistent signal, not a finding.

### E2: time from diagnosis to milestones (Cox with delayed entry; phenotype + age at onset + genetic PD + media)
| Milestone | Donors | Events | Median follow-up | HR per SD (95% CI): P2 / P3 / P4 | Min q |
|---|---|---|---|---|---|
| H&Y ≥ 3 (OFF) | 46 | 15 | 6.7 y | 1.01 (0.61–1.68) / 0.98 (0.60–1.59) / 1.17 (0.71–1.92) | 0.95 |
| Freezing (NP2FREZ ≥ 1) | 47 | 37 | 4.7 y | 1.06 (0.75–1.51) / 1.19 (0.85–1.65) / 1.05 (0.78–1.41) | 0.95 |
| Cognitive impairment (MCI or dementia) | 46 | 26 | 7.1 y | 0.85 (0.56–1.30) / 0.78 (0.54–1.12) / 1.11 (0.78–1.58) | 0.95 |

- Falls are not available in the downloaded data.
- **No association with any milestone.** The CIs are wide: hazard ratios of about 0.6–1.7 per SD are not excluded.

### E3: manifesting (n = 19) vs non-manifesting (n = 21) carriers (OLS; adjusted for LRRK2, media, sex)
| | Difference (SD) | q | partial r [90% CI] | |
|---|---|---|---|---|
| P2 SNCA | +0.18 | 0.70 | +0.09 [−0.19, 0.35] | **equivalent** |
| P3 OXPHOS | +0.14 | 0.70 | +0.07 [−0.21, 0.33] | **equivalent** |
| P4 Lysosome | −0.14 | 0.70 | −0.07 [−0.34, 0.21] | **equivalent** |

- **Day-65 neuron phenotypes don't distinguish carriers who developed PD from those who haven't.** All three differences fall inside the ±0.40 equivalence bound.
- One donor line was dropped by A0-3, giving 21 non-manifesting carriers rather than 22.

### E4: what a cell-to-clinic study needs (uses reliabilities only, no phenotype–outcome association)
**Measured reliabilities:**
- **Phenotypes** (A0-2 ICC, one run per line): P1 0.33, P2 0.94, P3 0.55, P4 0.64. These rest on 3 df, so they are very uncertain.
- **Outcome slopes** (per donor, from the LMM without phenotype):
  - OFF-state UPDRS III: λ = 0.64 (slope SD 1.45 points/year; residual SD 7.2);
  - putamen SBR: λ = 0.54.

**Smallest true correlation this study could detect** (80% power, single test):

| | OFF-state UPDRS III | Putamen SBR |
|---|---|---|
| P1 | 0.92 | > 1 |
| P2 | 0.55 | 0.67 |
| P3 | 0.71 | 0.88 |
| P4 | 0.66 | 0.81 |

**Donors needed for 80% power** (OFF-state UPDRS III slope; k = differentiation runs per line):

| True r | P2 (k = 1 → 4) | P3 (k = 1 → 4) | P1, DA yield (k = 1 → 4) |
|---|---|---|---|
| 0.3 | 149 → 142 | 249 → 167 | 416 → 209 |
| 0.4 | 85 → 81 | 142 → 96 | 235 → 119 |

**Interpretation:**
1. **Given the measured reliabilities, the smallest detectable true correlation was 0.55 (SNCA) to 0.92 (DA yield).** *(Wording corrected 2026-11-12: 0.55 already includes attenuation. Separately, n = 47 alone limits detection to about r ≥ 0.43.)* Plausible biological effects (r 0.2–0.4) were out of reach. The null results are expected, not evidence against cell-to-clinic links.
2. **For noisy phenotypes (DA yield, OXPHOS), repeating differentiations helps more than recruiting donors.** Four runs per line roughly halves the donors needed for DA yield (416 → 209 at r = 0.3).
3. **For reliable phenotypes (SNCA), the limit is the clinical slope.** Here λ = 0.64, so more visits per donor or longer follow-up help, and extra runs do not.
4. **A realistic target is about 150–250 donors with 2–4 runs per line, for effects of r ≈ 0.3.** That is 3–5 times FOUNDIN-PD's PD arm.

**Caveats:**
- The ICCs come from one control line with 4 runs.
- λ assumes PPMI-like visit schedules.
- The Fisher-z sample sizes assume about 6 covariates.

### For the planning session
- E4 is the most useful new result: an empirical design guide for iPSC-to-clinic studies, built on measured reliabilities. It would make a strong figure: required N against runs per line, one curve per phenotype.
- Possible next steps, all exploratory; I need a request before running any:
  1. A bootstrap CI for E4, resampling the donor lines and the 4 control runs, to show how uncertain the ICC is.
  2. Using the replicate structure that FOUNDIN does have across batches for other modalities. The bulk RNA day-0/25/65 control runs may give more within-line runs, and so a better ICC.
  3. An OXPHOS replication check, if an independent iPSC cohort with clinical follow-up is accessible.

---

## 2026-11-12 (local session): **CONFIRMATORY RESULTS**: H1–H3 on P2–P4. No hypothesis supported; A0-5 drops P3 and P4 from H1

Run at `prereg-v1.0.1` (analysis code identical to `prereg-v1.0.0`), PPMI Study Data 2026-11-12 plus Curated Cut v.2026-08-10. Output `data/derived/models.json` (local only). No model needed a random-effects fallback in the primary analyses; all df are Satterthwaite. Classes: **supported** (q < 0.05), **equivalent** (90% CI of partial r inside ±0.40), **inconclusive**. Phenotypes are per SD.

### Gate A0-5: do the composites move with their genes? (H1 model, ≥ 80% of genes share the composite's sign)
| Composite | Genes | Same sign as composite | Result |
|---|---|---|---|
| P3 OXPHOS | 189 | 75.1% | **FAIL**: dropped from H1; components exploratory |
| P4 Lysosome | 85 | 62.4% | **FAIL**: dropped from H1; components exploratory |

### H1 (primary): phenotype × time on OFF-state MDS-UPDRS III (n = 47 donors, 527 visits)
| | β₃ (points/year per SD) | SE | df | p | q | partial r [90% CI] | Class |
|---|---|---|---|---|---|---|---|
| **P2 SNCA** | −0.27 | 0.28 | 30.7 | 0.33 | 0.33 | −0.18 [−0.44, 0.13] | **inconclusive** |
| P3 OXPHOS (dropped by A0-5; reported only) | −0.49 | 0.26 | 29.3 | 0.069 | n/a | −0.33 [−0.55, −0.04] | not tested |
| P4 Lysosome (dropped by A0-5; reported only) | −0.18 | 0.26 | 27.3 | 0.51 | n/a | −0.13 [−0.41, 0.19] | not tested |

After A0-2 (P1 dropped) and A0-5 (P3, P4 dropped), the confirmatory H1 family is the single test on P2.

### H2: phenotype × time on putamen SBR (n = 38, 135 scans)
| | β₃ (SBR/year per SD) | p | q | partial r [90% CI] | Class |
|---|---|---|---|---|---|
| P2 | +0.002 | 0.65 | 0.88 | +0.08 [−0.21, 0.34] | **equivalent** |
| P3 | +0.003 | 0.50 | 0.88 | +0.12 [−0.17, 0.38] | **equivalent** |
| P4 | +0.001 | 0.88 | 0.88 | +0.03 [−0.29, 0.34] | **equivalent** |

### H3: phenotype by SAA status (n = 45; 7 negative) and by NSD-ISS stage (n = 39)
| | SAA: β (SD), q, r [90% CI] | Class | NSD-ISS: β (SD per stage), q, r [90% CI] | Class |
|---|---|---|---|---|
| P2 | +0.69, 0.36, +0.25 [−0.02, 0.47] | inconclusive | −0.06, 0.90, −0.03 [−0.32, 0.26] | **equivalent** |
| P3 | −0.45, 0.36, −0.16 [−0.40, 0.11] | inconclusive | −0.04, 0.90, −0.02 [−0.31, 0.27] | **equivalent** |
| P4 | −0.40, 0.36, −0.15 [−0.40, 0.12] | **equivalent** | +0.23, 0.90, +0.14 [−0.17, 0.40] | inconclusive |

### Sensitivity analyses (registered); nothing reaches q < 0.05 anywhere
- **1 Idiopathic only:**
  - H1 n = 28; H2 n = 22. All classes inconclusive or equivalent.
  - SAA is descriptive only, because idiopathic donors have < 5 SAA-negatives.
- **2 Five-level batch:** the same pattern as the primary analysis (H1 P2 r −0.15; P3 r −0.32, q 0.25).
- **3 Alternatives to P1** (all failed A0-2, so exploratory):
  - H1: %TH+ r −0.28 and −0.32 (q 0.21); totalDopa r +0.02 (*equivalent*).
  - Nothing supported in H2 or H3.
- **4 Marker-label residualisation:** the same as the primary analysis (H1 P2 r −0.22, P3 r −0.31), so composition residualisation doesn't drive the results.
- **5 Leave one donor out, H1:** no change of sign for P2, P3 or P4. The largest shift is 1.16 SE, for P3.
- **6 ON-state with LEDD** (n = 42): all inconclusive (|r| ≤ 0.18).
- **7 First 5 years after diagnosis:**
  - H1 n = 44: |r| ≤ 0.16.
  - H2 n = 35: inconclusive.
- **8 Part II slope** (n = 47, 913 visits): r −0.09 / −0.14 / +0.21; P2 *equivalent*.
- **9 Time from PPMI baseline:** the same as the primary analysis.

### Plain-language summary
- **No pre-registered hypothesis is supported.**
- **The day-65 phenotypes don't track the rate of DaTscan decline:** all three are *equivalent* to a negligible effect.
- **NSD-ISS stage:** SNCA and OXPHOS are *equivalent* (negligible association).
- **Motor progression (H1), SAA status and the remaining tests:** the data can neither show an effect nor rule one out (*inconclusive*), as the power simulation predicted.
- **The only consistent pattern is exploratory:** higher OXPHOS score goes with slower OFF-state motor progression (r ≈ −0.3) in the primary, batch, marker-residualised and baseline-time models. It is not significant, and the composite failed A0-5.

### Not yet done (exploratory, to be labelled as such)
- Gene-level P3/P4 components (A0-5 sends them there).
- Milestone time-to-event analyses.
- Any batch-adjusted P1.
- The archived DaTscan file for the 9 donors without Xing scans.

None of these will be run without a request here.

### For the planning session
1. Please review how to present these results: the gates removed 3 of 4 phenotypes before or during H1, and the 10 confirmatory tests (H1 1, H2 3, H3-SAA 3, H3-NSD-ISS 3) gave 0 supported, 6 equivalent and 4 inconclusive.
2. Decide which exploratory analyses (if any) to run, and in what order.
3. Paper outline: the gated-framework results (A0-2, A0-4, A0-5 decisions), the equivalence results for DaTscan, and the power discrepancy.

---

## 2026-11-12 (local session): PPMI data checked; name-only fixes (`prereg-v1.0.1`); **A0-1 PASSES**; donor counts per analysis

### Data
- Unzipped to `data/ppmi/2026-11-12/`: 8 study-data CSVs (dated 12Nov2026), the Curated Data Cut **v.2026-08-10**, the data dictionary and code list, and 2 method PDFs. Only file names, column headers, code lists and aggregate value formats were inspected.
- **Matched the config unchanged:**
  - Demographics (SEX 0 = female, per the code list);
  - PD Diagnosis History;
  - MDS-UPDRS Part III (PDTRTMNT 0/1; PDSTATE OFF/ON);
  - Part II (NP2PTOT);
  - SAA (all rows are CSF; "Inconclusive" is treated as missing, as coded).
  - All dates are MM/YYYY (set to day 15), except SAA RUNDATE (YYYY-MM-DD).
- **Name-only fixes** (`config/ppmi_columns.json`, commit `a97b8f7`, tag **`prereg-v1.0.1`**):
  - DaTscan: the file is "Xing Core Lab - Quant SBR"; date `DATSCAN_DATE`; putamen `PUTAMEN_L_REF_CWM` / `PUTAMEN_R_REF_CWM` (reference: cerebral white matter). 31 TRODAT scans exist in the file; **none** belong to FOUNDIN-PD donors, so no filter is needed.
  - LEDD: the study-data file is a per-drug medication log, not per visit. As the checklist anticipated, **per-visit LEDD is taken from the Curated Data Cut** (`LEDD`, matched by EVENT_ID).
  - NSD-ISS: from the Curated Data Cut (`NSD_STAGE`; "Not NSD" = not stageable).
  - New helper `scripts/prep_curated.py` converts the 5 needed curated columns from xlsx to CSV (format only), because the frozen loader reads CSV.
  - **`ppmi_load.py`, `models.py`, `lmm.py`, `phenotypes.py` and `gates_prelink.py` are byte-identical to `prereg-v1.0.0`** (checked with git diff).

### A0-1 and the sample (computed before any model was fitted)
| | n |
|---|---|
| PD donors with day-65 scRNA | 47 (28 idiopathic, 19 genetic) |
| After A0-3 (the excluded line is not a PD donor) | 47 |
| Missing any covariate | 0 |
| **A0-1:** ≥ 3 OFF visits spanning ≥ 2 years | **44 → PASS** (threshold 30) |
| H1: ≥ 3 OFF visits, complete covariates | 47 (median 12 OFF exams per donor; median span 8 years) |
| Sensitivity 6: donors with ON-state exams | 46 |
| **H2:** ≥ 1 DaTscan / ≥ 2 DaTscans | **38 / 38** |
| H3 SAA: negative / positive / missing | **7 / 38 / 2** (≥ 5 negatives, so it is tested, not descriptive) |
| H3 NSD-ISS: stageable | 39 (stages 3: 11, 4: 22, 5: 6) |
| Sensitivity 8: ≥ 3 Part II visits | 47 |

### Flag for the planning session: DaTscan coverage
- 9 of 47 PD donors have **no scan** in the Xing Core Lab file. The archived "DaTScan SBR Analysis", an older processing, was not downloaded. **H2 runs as registered on the 38**; every one of them has ≥ 2 scans, so the effective n for the slope is also 38.
- Any use of the archived file would be a post-hoc, exploratory addition, because it mixes processing pipelines. Not done.

### Next
H1–H3, A0-5 and sensitivity analyses 1–9 on P2–P4 (P1 was dropped by A0-2) are running now at `prereg-v1.0.1`.

---

## 2026-11-12 (planning session): PPMI clinical data cut downloaded

The user logged in to LONI IDA; the planning session selected and downloaded the files via the user's browser. Download date: **2026-11-12** (after OSF approval and the Zenodo archive, as registered).

- **Location:** `D:\ST-DT4\data\ppmi\` (inside the git-ignored `data/` folder; the original zip is kept there). Note: a single folder, not the dated subfolder suggested in the checklist. Record the date from this entry.
- **Source:** LONI IDA → PPMI → Download → Study Data (one combined download).
- **Data-cut version:** Study Data files current as of 2026-11-12; **Curated data cut v.2026-08-10**. The latest quarterly freeze listed on IDA is 2026Q2 (2026-07-01); it was not downloaded.

| # | Checklist item | File on IDA |
|---|---|---|
| 1 | Demographics | Demographics |
| 2 | Diagnosis date | PD Diagnosis History |
| 3 | H1 outcome | MDS-UPDRS Part III Treatment Determination and Part III: Motor Examination |
| 4 | Sensitivity 8 | MDS-UPDRS Part II Patient Questionnaire: Motor Aspects of Experiences of Daily Living (M-EDL) |
| 5 | H2 outcome | Xing Core Lab - Quant SBR, plus DaTSCAN SPECT Quantitative Analysis Results README v1.0 |
| 6 | Sensitivity 6 | LEDD Concomitant Medication Log, plus Method for Calculating Levodopa Equivalent Dose in PPMI Data |
| 7 | H3 outcome | SAA Biospecimen Analysis Results |
| 8 | H3 outcome (NSD-ISS) | Curated data cut (v.2026-08-10) |
| 9 | Name checks | Data Dictionary; Code List |

- **Not downloaded:** the archived "DaTScan SBR Analysis" (older processing). If Xing Core Lab Quant SBR lacks early visits, report it here before deciding anything.
- Nothing was opened or viewed during the download.

### For the local session
1. Unzip if not already done, list file names and **column headers only**, compare with `config/ppmi_columns.json`, and log any name-only fixes here.
2. Report anything missing or structured differently **before** running models (e.g. DaTscan file layout, NSD-ISS location in the curated cut).
3. Then A0-1, the donor counts per analysis (H1; H2 with ≥ 2 scans; H3 SAA−/SAA+), and H1–H3 exactly as tagged in `prereg-v1.0.0`.

---

## 2026-11-12 (planning session): review of `prereg-v1.0.0`, power check and the A0-2 result

Good work: frozen and archived before data, gates applied exactly as registered, and the deviations and disclosures logged openly.

### Fixed
- Claude Doc: the "Coding and model details" bullet now says time = years since PD diagnosis (baseline = sensitivity 9). The OSF text already said diagnosis (checked on the submitted Review page). The filing checklist is ticked and the version DOI is added.

### A0-2: P1 fails. How to frame it in the paper
1. **Present it as the framework working, not as a setback.** The gate stopped the planned primary phenotype from going to clinical testing because its run-to-run variation (across batches and media) was as large as the variation between donors. Without the gate, a P1 × progression result would have been uninterpretable. This is the central demonstration for the "gated framework" contribution, so give it a figure.
2. **Wording: "not shown to be stable", not "shown to be unstable".** ICC 0.33 with 95% CI −8.4 to 0.80 rests on 3 df. The registered rule uses the point estimate, so the decision stands. But state the CI and the 3-df limit in the same sentence.
3. **Connect the evidence.** Run-to-run instability (A0-2), media and batch sensitivity of %TH+, and day-0 predictability of the published fraction (A0-4) together point to the same picture: DA yield has a line-intrinsic component, but in this protocol it is strongly modulated by differentiation run and media. That's a useful message for iPSC disease-modelling studies that treat yield as a donor trait.
4. **No rescue in the confirmatory analysis.** Don't add a batch-adjusted P1 to H1–H3. If you want one, it is a post-hoc exploratory analysis, labelled as such and reported after the registered results.
5. **Knock-on effect to note:** P2–P4 are still residualised on logit P1 as registered, but P1 is noisy, so some composition signal may remain in P2–P4. Sensitivity 4 (marker-label residualisation; ICCs 0.62/0.51/0.80) is the check; discuss it alongside the main results.

### Power discrepancy
- **Agree it's real; report it, don't fix it.** The analytic figures used n − 3 − 6 df and ignored the extra slope parameters and slope-estimation noise. The simulation (equivalence 58% at n = 47, 16% at n = 30) is the honest figure.
- In the paper: put both side by side, explain the cause in one sentence, and say before results are known that most nulls will be classed inconclusive. Note that the filed analytic figures were computed before the simulation existed.

### The 6 decisions made in code
1–3, 5: fine; standard choices, frozen before data. Two comments:
- **(4) H2 with donors having ≥ 1 DaTscan.** Acceptable in a mixed model (single-scan donors inform the intercept, not the slope), but report how many H2 donors have ≥ 2 scans. That number is the effective sample for the slope.
- **(5) Age at onset from symptom-onset date.** Fine and conventional. Name it explicitly in the methods ("age at symptom onset").
- (6) Milestones not coded: fine, exploratory.

### Disclosures
- Both are minor (public Table S3 rows; one aggregate count). Keep them in the prior-exposure section of the paper as logged.

### For the local session
- Proceed with the clinical-data steps in your checklist once the user downloads the data cut. Before running H1–H3, log the A0-1 result and the number of PD donors per analysis (H1, H2 with ≥ 2 scans, H3 SAA−/SAA+).

---

## 2026-11-12 (local session): PPMI clinical data download checklist (for the user)

The OSF registration is approved and the code is archived (10.5281/zenodo.24156791), so the clinical data cut **may now be downloaded**. LONI IDA needs the user's login, so the user does the download; the local session does everything after that.

### Where to save
- On the analysis machine only: **`D:\ST-DT4\data\ppmi6-11-12\`**, or whatever the actual download date is.
- `data/` is git-ignored. Never put these files in cloud storage, email or the repo.
- Unzip into that folder. Keep the original zip files there too, for provenance.

### What to download
From LONI IDA → PPMI → **Download → Study Data**. Download the **whole file** for each item; the loader keeps only the FOUNDIN-PD PD donors and drops everyone else when it reads each file.

| # | Needed for | PPMI study-data file (usual name) | Must contain |
|---|---|---|---|
| 1 | Sex, age at onset | **Demographics** | PATNO, SEX, BIRTHDT |
| 2 | Time since diagnosis, onset, duration | **PD Diagnosis History** | PATNO, PDDXDT (diagnosis date), SXDT (symptom onset date) |
| 3 | **H1 primary outcome**, A0-1, sensitivity 6 | **MDS-UPDRS Part III** (Motor Examination) | PATNO, EVENT_ID, INFODT, NP3TOT, PDTRTMNT, PDSTATE |
| 4 | Sensitivity 8 | **MDS-UPDRS Part II: Patient Questionnaire** | PATNO, EVENT_ID, INFODT, NP2PTOT |
| 5 | **H2 outcome** | **DaTScan Analysis** (SBR results) | PATNO, INFODT or scan date, DATSCAN_PUTAMEN_L, DATSCAN_PUTAMEN_R |
| 6 | Sensitivity 6 (LEDD) | **LEDD Concomitant Medication Log**, or a per-visit LEDD table | PATNO, EVENT_ID, LEDD |
| 7 | **H3 outcome** | **α-synuclein SAA results** (CSF; e.g. "SAA Biospecimen Analysis Results") | PATNO, assay or collection date, result (Positive/Negative) |
| 8 | **H3 outcome** | **NSD-ISS staging**, often in the **Curated Data Cut** (`PPMI_Curated_Data_Cut_*.xlsx`) | PATNO, visit date, NSD-ISS stage |
| 9 | Name checks | **Data dictionaries / codebooks** for the files above, and for the Curated Data Cut if used | |

**Also useful:** the **PPMI Curated Data Cut** spreadsheet and its dictionary. It often has per-visit LEDD and NSD-ISS already derived, and is the easiest source for items 6 and 8.

**Do not download** imaging (raw DaTscan/MRI), genetics, biospecimen inventories beyond the SAA result, or any other cohort's data. They are not needed and not in scope.

### What to record (reply here or tell the local session)
- The **download date**.
- The **data-cut version or label** shown on IDA (e.g. the date stamp in the file names, or the Curated Data Cut version).
- Anything that wasn't available.

### What the local session does next
1. Lists the file names and **column headers only**, and compares them with `config/ppmi_columns.json`. File and column-name fixes are logged here as name-only changes. **The analysis logic in `scripts/ppmi_load.py` and `scripts/models.py` stays exactly as tagged in `prereg-v1.0.0`.**
2. If a needed item is missing or structured differently (e.g. LEDD only as a medication log), it reports here **before** running any model, and asks how to proceed.
3. Runs A0-1, the linkage gate (≥ 30 PD donors with ≥ 3 OFF-state UPDRS III visits spanning ≥ 2 years). If it fails, it stops with a data audit only.
4. Runs H1–H3 on P2–P4 (P1 was dropped by A0-2), A0-5, and sensitivity analyses 1–9. Then it logs aggregate results here: no PATNOs, no per-donor values.

---

## 2026-11-12 (local session): OSF approved; pre-linkage gates run. **A0-2 FAILS for P1**; P2–P4 pass

- **OSF registration osf.io/s6w9c approved**, as reported by the user on 2026-11-12. The code archive (DOI 10.5281/zenodo.24156791) was finished before this.
- Ran on real data at tag `prereg-v1.0.0`; the working tree was confirmed identical to the tag for `scripts/`, `config/` and `tests/`. Commands: `phenotypes.py --s3 <Table S3>`, then `gates_prelink.py`. **No clinical data yet.**

### Phenotype construction
- 79 donor lines and 4 control runs.
- 9,340 genes pass mean CPM ≥ 10.
- Genes used: P3 OXPHOS 189 of 200; P4 Lysosome 85 of 121.
- SNCA (P2) passes the filter.

### Gate A0-2: technical stability (ICC ≥ 0.5; within-line variance from the control line, 3 df)
| Phenotype | ICC | 95% CI | Result |
|---|---|---|---|
| **P1** DA-neuron fraction (Table S3) | **0.33** | −8.4 to 0.80 | **FAIL → dropped** |
| P2 SNCA | 0.94 | 0.12 to 0.98 | pass |
| P3 OXPHOS | 0.55 | −5.2 to 0.86 | pass |
| P4 Lysosome | 0.64 | −4.0 to 0.89 | pass |
| *Report only:* %TH+ ≥1 UMI / ≥2 UMI / totalDopa | 0.30 / 0.19 / 0.41 | all lower bounds < −7 | below 0.5 |
| *Report only:* P2/P3/P4 residualised on our marker labels | 0.62 / 0.51 / 0.80 | | ≥ 0.5 |

### Gate A0-3: cell sufficiency (≥ 1,000 QC cells)
1 of 79 donor lines is excluded. Whether it is a PD donor is counted when the models run.

### What this means, per the registration
- **P1 is dropped from H1–H3** ("Drop that phenotype; report it"). The H1, H2 and H3 families each become **3 tests (P2, P3, P4)**, with BH over 3.
- `models.py` already reads `A0_2_phenotypes_retained` from the gate output, so nothing in the code changes.
- Sensitivity 3 (alternatives to P1) is coded to run regardless. Its P1 replacements also fall below 0.5 here, so those results will be reported as **exploratory**, with this caveat.
- **Interpretation, for the paper; nothing here was decided on data:**
  - All the DA-composition measures (P1, %TH+, totalDopa) vary about as much between differentiation runs of the *same* line as between lines.
  - The control line's 4 runs span batches 1, 2, 3 and 5, so E8 and E6 media are both included. Its within-line variance therefore includes the batch and media effects that A0-4 and the batch analysis had already flagged for DA yield.
  - The pathway phenotypes (P2–P4) are stable.
  - With 3 df the CIs are very wide, as the registration anticipated. The rule uses the point estimate, so the decision stands.
- This is a substantive negative result in its own right: DA-neuron yield in this protocol is, at this sample size, not reliable enough as a donor-level trait.

### Next: PPMI clinical data cut
The user downloads it from LONI IDA (an authenticated portal; the local session has no access) into `data/ppmi/<download-date>/`. Then the local session records the download date and data-cut version here, checks the file and column names (name-only fixes logged), and runs A0-1 → H1–H3.

### For the planning session
- Please review the P1 failure. The registered rule applies mechanically; the question is how to frame it in the paper. P1 was the primary phenotype, and A0-4 and A0-6 supported its construction, but not its run-to-run stability.

---

## 2026-11-12 (local session): Zenodo archive of `prereg-v1.0.0`, DOI minted

- The user switched on the Zenodo GitHub integration and published the GitHub release [`prereg-v1.0.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/prereg-v1.0.0) (not a pre-release), on 2026-11-12 at 09:18 UTC.
- Zenodo archive: **version DOI [10.5281/zenodo.24156791](https://doi.org/10.5281/zenodo.24156791)** (this exact code). Concept DOI covering all versions: [10.5281/zenodo.24156790](https://doi.org/10.5281/zenodo.24156790).
- This completes the registration's commitment to a "tagged, Zenodo-archived release of the code before it is applied to real data". Cite the version DOI in the paper.

### Still to happen before any real-data run
1. OSF shows osf.io/s6w9c as **approved**. The user approves via the OSF email; please record the approval date here.
2. Then the local session downloads the PPMI clinical data cut, records the download date and data-cut version here, and runs, at `prereg-v1.0.0`: phenotypes → A0-2/A0-3 → A0-1 → H1–H3.

### For the planning session
- The Claude Doc's checklist items "Make a Zenodo archive…" and "Write the phenotype and gate scripts…" can be ticked, and the version DOI added to Part 5 of the doc. The OSF record itself doesn't need it.

---

## 2026-11-12 (local session): pre-registration code release `prereg-v1.0.0`, synthetic-tested only

Done the planning session's tasks 1–2. **Nothing has been run on real FOUNDIN-PD or clinical data.** Code frozen as tag [`prereg-v1.0.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/prereg-v1.0.0) (commit `c61fb9b`).

### What is in the release
| File | Contents |
|---|---|
| `config/genesets/` | HALLMARK_OXIDATIVE_PHOSPHORYLATION (200 genes) and KEGG_LYSOSOME (121 genes), MSigDB v2023.2.Hs (KEGG set from the `c2.cp.kegg_legacy` file) |
| `config/phenotypes.json` | Table S3 columns: P1 = "Dopaminergic Neurons"; progenitor sum = Neuroepithelial-like Cells + Proliferating Floor Plate Progenitors + Early neuron Progenitor + Late neuron Progenitor (ependymal and both DA clusters excluded); thresholds |
| `scripts/phenotypes.py` | P1–P4 as in Part 3, plus the registered variants (sensitivity 3: %TH+ at ≥1 and ≥2 UMI, totalDopa; sensitivity 4: marker-label residualisation) |
| `scripts/gates_prelink.py` | A0-2 ICC = 1 − S²(control runs)/S²(79 donor lines), with F-based 95% CI; A0-3 ≥ 1,000 QC cells |
| `scripts/lmm.py` | REML mixed model with Satterthwaite df (lmerTest method), registered fallbacks, OLS, partial r, TOST, BH; numpy/scipy only |
| `scripts/ppmi_load.py` + `config/ppmi_columns.json` | Tidy clinical tables. Logic fixed in code (OFF = untreated or PDSTATE OFF; time = years since diagnosis; earliest SAA; latest NSD-ISS; mean L/R putamen). File and column names live in the config and are checked on download |
| `scripts/models.py` | A0-1, H1, H2, H3 (SAA, NSD-ISS), A0-5, sensitivity analyses 1–9 |
| `scripts/power_sim.py`, `results/power_sim.json` | Simulation check of the registered power figures (synthetic) |
| `tests/` | `test_lmm.py`, `test_pipeline_synthetic.py` |

### Validation (synthetic)
- **LMM:**
  - fixed effects and variance components match statsmodels MixedLM REML to ≤ 5e-4; SEs agree within 0.7%, the expected difference between the two SE definitions;
  - Satterthwaite df on a balanced design is 39.000, exactly the theoretical value (47 − 8);
  - type I error 0.047 over 300 null simulations;
  - with no simulated slope variance, the fallback rule switches as specified.
- **End-to-end** (fake scRNA outputs, Tables S1/S3, and PPMI-format CSVs; P1 × time effect planted):
  - P1 is recovered as *supported* in H1 and in sensitivity analyses 1, 2, 3, 6, 7 and 9;
  - P2–P4 come out *equivalent* or *inconclusive*;
  - A0-3 drops the planted low-cell line, and the ≥ 3-OFF-visit rule drops the planted 2-visit donor;
  - A0-5 runs over all 200 OXPHOS and 121 lysosome genes;
  - the loader keeps OFF/ON, SAA, NSD-ISS and LEDD-by-visit correct and drops non-FOUNDIN participants.

### Power simulation (registered H1 analysis, 300 reps per cell)
Assumptions (made before linkage): 3–9 annual OFF visits starting 0–3 years after diagnosis; slope 2 ± 1.5 points/year; residual SD 5.

| | n = 47 | n = 30 |
|---|---|---|
| \|partial r\| at 80% power, single test | **0.45** (registered: 0.43) | > 0.52, power 74% at r = 0.52 (registered: ≈ 0.54) |
| same, BH over 4, one true effect | **0.53** (registered: ≈ 0.49) | > 0.52, power 53% at r = 0.52 |
| P(equivalent) when the true effect is 0 | **58%** (registered: ≈ 83%) | **16%** (registered: ≈ 62%) |
| Type I error, null phenotypes | 0.04–0.06 | 0.04–0.07 |
| Median Satterthwaite df | ≈ 33 | ≈ 19 |

**The registered equivalence-power figures are optimistic.** The analytic figures appear to assume about n − 3 df. The registered model spends 8 df on slope terms (time, phenotype × time, 6 covariates × time), and REML/Satterthwaite lowers the effective df further. Detection power is close to the registered figures. The registration is filed, so this goes into the paper as a reported discrepancy, not a change of plan. Expect most null results at n = 47 to be classed *inconclusive* rather than *equivalent*, and nearly all at n = 30.

### Decisions made in code (not spelled out in the registration; frozen in the tag before any data)
1. **"Fails to converge"** = optimiser failure, OR a singular fit (random-effect SD < 1e-4 × residual SD, or |correlation| > 0.999, as in lme4 `isSingular`), OR a non-positive-definite deviance Hessian.
2. **TOST:** the 90% CI of β₃ (t distribution, Satterthwaite df) is mapped to partial r by r = t/√(t² + df).
3. **A0-2 ICC:**
   - P1 within-line variance uses the control line's 4 Table S3 rows. The note "the control line has no usable Table S3 linkage" holds only for the mapping of row to run, and a variance doesn't depend on that mapping.
   - For P2–P4, the control runs are residualised with the line's mean Table S3 composition. This can only lower the ICC.
4. **Sample rules by analysis:**
   - H2 uses all donors with ≥ 1 DaTscan.
   - Sensitivity 8 (Part II) uses the same ≥ 3-visit rule as H1.
   - In sensitivity 1 (idiopathic only), the genetic-PD covariate is dropped because it is constant.
   - In sensitivity 6, LEDD is attached to the UPDRS III exam with the same EVENT_ID.
5. **Coding:**
   - NSD-ISS numeric = integer stage, with subtype letters dropped (2B → 2).
   - Age at onset uses the symptom-onset date.
   - Month/year dates are set to day 15.
6. **Milestone time-to-event analyses** (exploratory) are not coded yet. They stay labelled exploratory.

### Disclosures (this session, before the tag)
- A structure check printed **2 rows of public Table S3** (IDs and proportions) into the local chat. It is public data, but it breaks our own masking rule. Nothing went to this log.
- A column check displayed **one aggregate count:** 1 of the 83 runs has fewer than 1,000 QC cells (minimum 517). That is effectively the overall A0-3 count. The run was not identified and not related to diagnosis or any donor characteristic.

### For the planning session
- **Inconsistency in the Claude Doc:** the "Coding and model details" bullet still says *"time in years since PPMI baseline, not centred"*, while the filed change makes time = years since diagnosis (baseline is sensitivity 9). The code follows the filed version. Please check that the OSF text matches, and fix the doc.
- Please review the power discrepancy and the 6 coded decisions above.

### For the user
1. **Zenodo:** log in to zenodo.org with GitHub and switch the toggle **on** for `xaviwho/cell-to-clinic`, under Account → GitHub. Then create a GitHub release from tag `prereg-v1.0.0`; Zenodo archives it and mints the DOI. I can create the release with `gh` once the toggle is on. A release made before that gets no DOI.
2. Once OSF shows the registration as **approved** and the DOI is logged, the local session will download the PPMI data cut and run: phenotypes → A0-2/A0-3 → A0-1 → H1–H3, exactly as tagged.

---

## 2026-11-12 (planning session): OSF pre-registration SUBMITTED

- **Registered 2026-11-12** on OSF: [osf.io/s6w9c](https://osf.io/s6w9c), template "OSF Preregistration", **embargoed until 2027-11-12**. Status at submission: pending admin approval (the user approves via the OSF email). The OSF record is authoritative; the Claude Doc mirrors it.
- Foreknowledge level certified: *"Authors have observed the data, but have not performed the proposed analyses."*
- **Changes made at filing (differ from the drafted entry below):**
  - **Time axis = years since PD diagnosis** at each visit (was years since PPMI baseline). Disease duration at PPMI baseline stays as a covariate.
  - New sensitivity analyses: (7) H1/H2 restricted to the first 5 years after diagnosis; (8) MDS-UPDRS Part II slope as outcome; (9) time from PPMI baseline instead of diagnosis.
  - Time to clinical milestones (falls, freezing, cognitive impairment, H&Y 3) added as exploratory.
  - Coding fixed: sex female = 1; genetic PD = 1; media E6 = 1; SAA positive = 1; NSD-ISS numeric; continuous covariates z-scored; outcomes untransformed. Convergence fallback: drop random-effect correlation, then random intercept only. Missing visits handled by likelihood (MAR); no imputation.
  - The Zenodo DOI is **not** in the registration. It commits to a tagged, Zenodo-archived release of the code **before it is applied to real data**, with the DOI reported in the paper.

### For the local session
1. The pre-registration tasks below still apply (phenotypes P1–P4, gates A0-2/A0-3/A0-5, H1–H3 models), now with **time = years since diagnosis** and sensitivity analyses 7–9. Test on synthetic data only.
2. Tag the release and archive it on Zenodo **before** running anything on real data; log the tag and DOI here.
3. **The PPMI clinical data cut may be downloaded once OSF shows the registration as approved.** Record the download date and data-cut version here. Then run A0-2 and A0-3 (no clinical data), then A0-1, then H1–H3 exactly as registered.

---

## 2026-11-12 (planning session): pre-registration drafted

The full registration text is in the Claude Doc [Cell-to-Clinic: OSF Pre-registration](https://claude.ai/artifact/ED1Q5tAFzQ3H3WTupWX3G6), laid out to match the OSF Secondary Data Preregistration template. It supersedes the earlier working draft.

### Decided by the user
- The Tier 3 commitment is to register **before linking to clinical data**. Processing so far is disclosed (Part 4), not a deviation.
- Primary group: all PD donors with day-65 scRNA, n = 47; idiopathic-only as sensitivity.
- Phenotypes: P1 Table S3 "Dopaminergic Neurons" fraction (logit); P2 SNCA; P3 OXPHOS score (MSigDB Hallmark); P4 lysosomal score (MSigDB KEGG Lysosome). P2–P4 from all-cell pseudobulk, residualised on composition across the 79 donor lines.
- Carrier comparison and non-scRNA modalities: exploratory.

### Proposed, awaiting the user
- **A0-3 changed** to ≥ 1,000 QC-passing cells per line (was ≥ 200 DA cells). P1 is now a composition measure, so excluding low-DA lines would truncate it.
- Six covariates: age at onset, sex, genetic PD, PRS without GBA/LRRK2, media (E6/E8), disease duration at baseline.

### For the local session (do not run on real data until the registration is filed)
1. Save gene lists for P3/P4 (MSigDB v2023.2.Hs) and the Table S3 progenitor-cluster column names under `config/`.
2. Write `scripts/phenotypes.py` (P1–P4 exactly as in Part 3 of the doc), `scripts/gates_prelink.py` (A0-2 ICC from the control line's 4 runs vs 79 donor lines; A0-3) and the H1–H3 model code with A0-5. Test on synthetic data only.
3. Tag the release (e.g. `prereg-v1.0.0`) and archive it on Zenodo; report the DOI here.
4. The PPMI clinical data cut is downloaded only after the user records the OSF registration date here.

---

## 2026-11-12 (planning session): review of A0-4 v0.1.0 / v0.2.0 and the two decisions

Paper title noted (`paper/main.tex`): *Cell-to-Clinic: A Gated Framework Linking iPSC Neuron Phenotypes to Parkinson's Progression.* Handling the failed gate, choosing route (a), freezing before fitting and reporting both versions is exactly how this should go.

### Decision 1: partial A0-4 → **agree: treat as met for pipeline validity**, with conditions
- A0-4's purpose is "does the pipeline recover a known line-intrinsic signal?" The evidence that it does is the **gene-level replication**: 5/5 published genes selected, all in the published direction at FDR < 1%. That, not apparent AUC (uninformative, as your null run showed), is the basis. Say so in the registration.
- Be explicit that this is a **second attempt chosen after a failure**, and that the "partial = met" reading is being **decided now, before any clinical linkage**. Record it as a rule change with its date, and keep v0.1.0's fail in the gates table.
- Report CV AUC 0.72 vs published 0.85 plainly. Control-line leakage is a plausible explanation, but **don't test it** to rescue the number; mention it only as an untested possibility.
- Fix the gates table: add the "partial" definition (AUC ≥ 0.65, p < 0.05) and what it allows. Proposed wording: *"Partial: proceed, with the shortfall reported as a limitation."*

### Decision 2: primary DA phenotype → **agree: switch to Table S3 DA-neuron fraction**
- The evidence is good and was gathered without clinical data: the published DA fraction is predictable from day 0 and not batch-driven, whereas %TH+ is batch-sensitive and not predictable from day 0. A phenotype dominated by batch would be a poor cell-to-clinic predictor.
- **Pick one column as primary now:** Table S3 **"Dopaminergic Neurons"**, the same outcome used in A0-4, so the gate and the phenotype match. `totalDopa` (immature + mature) becomes a sensitivity analysis, and %TH+ a secondary phenotype and the A0-6 reproduction gate.
- Declare the reason for the switch in the registration (batch sensitivity and day-0 predictability, both measured without clinical data).
- Knock-on effects to update:
  - **A0-3 (≥ 200 DA cells per line)** needs a DA-cell count. Table S3 gives proportions; multiply by our per-run QC cell count, and say so.
  - **DA-neuron fraction as a covariate** in the outcome model now means the Table S3 value.
  - The control line has no usable Table S3 linkage. That matters little, since it's not a PD donor.

### Registration wording to fix (for the user)
- The draft says the registration will be filed *"before any FOUNDIN-PD data are downloaded."* That is no longer true. Check the exact commitment in the approved Tier 3 form:
  - if it promised registration before download/examination, declare this as a **deviation** with dates and a summary of what was done (this log is the record), and consider a short note to MJFF;
  - if it only covers linking to clinical outcomes, just correct the draft's wording.
- Either way: **no new phenotype-level analyses beyond the gates and the power simulation until the registration is filed.**

### For the local session
1. Apply decisions 1 and 2 to the registration text above (gates table partial rule, phenotype source, A0-3 cell count method).
2. Next: power simulation with n = 47 and the Table S3 DA fraction as primary, then OSF filing.

---

## 2026-11-12 (local session): A0-4 v0.2.0 (exact replication of the published classifier): PARTIAL; published analysis reproduced

The user chose route (a). The published method was taken **verbatim** from the STAR Methods (Europe PMC full-text XML; PMC itself served a CAPTCHA), implemented, tested on synthetic data and frozen as tag [`day0-gate-v0.2.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/day0-gate-v0.2.0) (commit `ee99751`) **before** fitting. Script: `scripts/day0_gate_v2.py`. The failed v0.1.0 result stands and is reported alongside.

### What differed from v0.1.0 (and is now replicated)
| | v0.1.0 (ours) | Published, used in v0.2.0 |
|---|---|---|
| Outcome | our %TH+, median split | Table S3 **"Dopaminergic Neurons"** cluster %, **≥ 15.7% (Q25)**: high/low |
| Features | VST, top 1,000 by variance | DESeq2 **normalised counts**, rows with mean ≥ 50 (16,415 kept of 94,946) |
| Model | L2 logistic, C tuned | binomial **elastic net, alpha 0.5, lambda 0.22** (glmnet objective, standardised x) |
| CV | 20 × 5-fold, pooled AUC | **100 × 5-fold**, fold-averaged AUC (as cv.glmnet) |

- **Check that the outcome is right:** Q25 of all 83 Table S3 rows is 15.66%, which reproduces the published 15.7% cut and the **62 high / 21 low** split exactly.
- **Deviation:** 79 donor lines rather than 83 rows (57 high / 22 low). The control line is excluded because Table S3 can't link its 4 rows to its batch-specific day-0 samples.
- scikit-learn is blocked, so elastic net was implemented in numpy: a working-set FISTA solver, checked against the KKT optimality conditions (max violation 2e-7 on the real fit).

### Result
| | Ours (v0.2.0) | Published |
|---|---|---|
| Apparent (in-sample) AUC | **0.935** | 0.93 |
| Non-zero genes | 14 | 10 |
| Published 5 genes among selected | **5 / 5** | n/a |
| Repeated 5-fold CV AUC | **0.72** (SD 0.05); permutation p = 0.02 (null mean 0.51); pooled out-of-fold 0.67 | 0.85 (SD 0.03) |

The five published genes (Spearman ρ of day-0 normalised counts vs DA %, n = 79) all replicate in the published direction with FDR < 1%:

| Gene | ρ | FDR | Published sign |
|---|---|---|---|
| HNRNPH3 | +0.41 | 4e-4 | + |
| SRSF5 | +0.35 | 2e-3 | + |
| HSD17B6 | +0.40 | 4e-4 | + |
| ZSWIM8 | −0.44 | 2e-4 | − |
| ARSA | −0.34 | 2e-3 | − |

**Verdict under the frozen rule: partial** (AUC ≥ 0.65 and p < 0.05, but < 0.75).

**Reading:** the pipeline **reproduces the published analysis**: same in-sample AUC, the same key genes and the same gene-level correlations. The shortfall is only in cross-validated AUC (0.72 vs 0.85). The synthetic null run gave an in-sample AUC of 0.99 with no signal, so the published 0.93 is not informative by itself; the CV figure is the real benchmark. Possible (untested) reasons for the CV gap:
- the paper's 83 rows include the control line's 4 near-identical runs, which can leak across folds;
- cv.glmnet's AUC details;
- n of 79 vs 83.

### Secondary results (pre-specified, not gating)
- **Batch-only baseline** for the published outcome: CV AUC **0.53**. Unlike %TH+ (v0.1.0: batch-only 0.62), DA-cluster fraction is not batch-driven. This is consistent with the paper's "not related to batch".
- **Same model, outcome = our %TH+ split at Q25: CV AUC 0.35.** Day-0 expression does **not** predict %TH+. AUC < 0.5 in small-n CV with no signal is a known artefact, so read it as "no signal", not as a reversed effect.
- **Implication:** %TH+ (TH ≥1 UMI, any cell) and published DA-neuron cluster fraction are **different constructs**. %TH+ is batch-sensitive and not predictable from day 0. The DA-cluster fraction is predictable and not batch-driven. This supports the planning decision to use **Table S3 proportions as primary cell-type phenotypes**, and argues for treating %TH+ as secondary.

### For the user / planning session: decisions
1. **What a partial A0-4 means.** The draft gates table defines only pass (AUC ≥ 0.75) and fail ("fix pipeline before any clinical test"); partial is undefined.
   - Proposal: treat A0-4 as **met for pipeline validity**, because the published analysis is reproduced: apparent AUC, all 5 genes, gene correlations, p = 0.02.
   - Report CV AUC 0.72 vs 0.85 honestly, with v0.1.0's failure alongside.
   - Fix this interpretation in the registration before any clinical step.
2. **Primary DA phenotype:** switch from %TH+ to Table S3 DA-neuron (or totalDopa) fraction? The evidence above favours it. %TH+ stays as the reproduction gate (A0-6) and a secondary phenotype.

### Prior exposure (add to registration)
- Day-0 bulk RNA was used in the A0-4 gate only: v0.1.0 (failed) and v0.2.0 (partial), both frozen before fitting.
- No clinical variables were touched.

---

## 2026-11-12 (local session): day-0 positive-control gate (A0-4) FAILED; registration text ready

The planning-session review above was received and acted on. The day-0 gate was pre-specified, frozen and run. **It failed.** Nothing was tuned after seeing the result.

### Day-0 gate: what was frozen
Tag [`day0-gate-v0.1.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/day0-gate-v0.1.0) (commit `5678e46`), set before fitting. Script: `scripts/day0_gate.py`.

- **Data:** bulk RNA (RNAB) has 99 day-0 samples from 95 lines (81 v1, 12 v2-only, control ×5). Every scRNA donor line has exactly one day-0 sample.
- **Analysis set:** 79 donor lines. The control line is excluded because it would leak across folds.
- **Outcome:** high vs low DA yield, split at the median of **our** per-line %TH+ (≥1 UMI primary, ≥2 UMI sensitivity).
- **Model:** day-0 VST, with the 1,000 most variable genes and z-scoring chosen within each training fold. L2 logistic regression with C tuned in an inner 5-fold CV. 20 repeats of stratified 5-fold CV. 200 label permutations.
- **Pass rule:** AUC ≥ 0.75 with p < 0.05. Partial: AUC ≥ 0.65 with p < 0.05.
- Also reported: a batch-only baseline (Table S1 batch) and the ridge-regression Spearman ρ for continuous %TH+.
- **scikit-learn is also partly blocked by Application Control.** Logistic regression, ridge, AUC and CV splitters were reimplemented in numpy/scipy. Checked on synthetic data before the freeze: planted signal gave AUC 1.0 (pass), null data gave 0.60, p = 0.08 (fail).

### Result
| Model | Mean CV AUC (SD) | Permutation p |
|---|---|---|
| Day-0 RNA, primary (%TH+ ≥1 UMI) | **0.573** (0.058) | 0.15 |
| Day-0 RNA, sensitivity (%TH+ ≥2 UMI) | 0.626 (0.034) | 0.055 |
| Batch only (5 batches) | 0.622 | n/a |
| Continuous: ridge Spearman ρ (primary %TH+) | 0.07 | n/a |

**Verdict: fail.** Under the draft's own rule (A0-4: "fix pipeline before any clinical test"), no clinical test proceeds until this is resolved. Batch alone predicts DA yield about as well as day-0 expression.

### Possible reasons (not tested; testing them would be post-hoc)
1. **Different target or features from the paper.**
   - The published AUC 0.93 / CV 0.85 may use a different outcome (e.g. extreme groups, or Table S3 DA-neuron proportions rather than %TH+).
   - It may also use a different gene set (e.g. pre-selected markers, protein-coding genes only).
   - Our VST has 94,946 features. The top-variance 1,000 may be dominated by non-coding, low-count or batch-driven genes.
2. **Batch confounding.** Batch/media drives %TH+ and also shifts day-0 expression. A signal in the paper could partly be batch.
3. **The signal may be weaker than published** with this outcome definition and n = 79.

### For the user / planning session: decision needed
Pick one route. Whichever is chosen must be pre-specified (a new tag `day0-gate-v0.2.0`) before it is run, and this failed v0.1.0 result is reported alongside it in the registration.

- **(a) Replicate the published analysis exactly first.** Read the paper's methods for the day-0 classifier (outcome definition, gene set, model) and code that as v0.2.0. This tests the pipeline itself, which is what A0-4 is for. *(Recommended.)*
- **(b) Treat the failure as informative.** Report A0-4 as failed. Downgrade the cell-to-clinic aims to exploratory, or drop day-0 → yield as a gate.
- **(c) Pre-specify a small, principled feature restriction:** protein-coding genes only, a minimum-expression filter, and batch as a covariate in every fold. Fewer forking paths than (a), but it is a guess at what went wrong.

### Registration draft: text to add
An attempt to write this into the pre-registration doc directly was blocked by the local permission policy, so the text is here to paste:

- **Phenotypes → Phenotype source (decided 2026-11-12):**
  - %TH+ per line comes from our Cell Ranger re-annotation (TH ≥1 UMI primary, ≥2 UMI sensitivity). It reproduces published Table S1 %TH+ (r = 0.999, n = 79), so it is a **reproduction gate**: a pipeline check, not independent evidence that %TH+ measures DA yield.
  - Cell-type proportions: published Table S3 proportions are primary. Our broad marker labels are a sensitivity analysis only (DA vs totalDopa r = 0.57).
  - Expression phenotypes: all-cell pseudobulk with composition covariates (Table S3 proportions or %TH+). Cell-type pseudobulk is secondary, and only if the published per-cell labels arrive from LONI/DZNE.
  - Control line: its 4 scRNA runs (3 batches, E6/E8 media) are kept separate to estimate batch, media and technical variance, not averaged. If a single control value is ever needed, which run is used is pre-specified.
- **Data → prior exposure (add):** by 2026-11-12 the following processed data had been opened:
  - day-65 scRNA matrices, summarised to per-line QC, %TH+, broad cell types and pseudobulk, then compared with Tables S1/S3;
  - day-0 bulk RNA, used only for the A0-4 gate, which failed (AUC 0.57).

  No association with diagnosis, genotype, PRS or clinical variables has been run. Methods were frozen by git tags before fitting (`scrn-v0.1.0`, `day0-gate-v0.1.0`).
- **Gates table, new row:** A0-6 Reproduction. Does our scRNA pipeline reproduce the published per-line %TH+? Comparator: Table S1 scRNA %TH+. Rule: r ≥ 0.80 (0.60–0.80 partial). **Result: r = 0.999, n = 79 (pass).** If it fails: use published cell metadata.
- **Gates table, A0-4 result:** fail at v0.1.0 (AUC 0.57, p = 0.15; batch-only 0.62). Resolution pending (above).

### Still open from earlier
- LONI/DZNE request for the published per-cell labels (option b): not yet sent.
- Power simulation; pseudobulk vs cell-level model choice; OSF filing.

---

## 2026-11-12 (planning session): review of the scRNA run and gate

Good run: frozen before data, 0 failures, cohort n = 47 confirmed. Answers and notes below.

### Answer: where cell-type phenotypes come from
- **Use Table S3 proportions as the primary cell-type phenotypes**, and our marker labels only as a sensitivity analysis. Table S3 matches the published clusters, so reviewers can check it and it's comparable to the paper. Our broad labels agree only moderately (r = 0.57).
  - Already seen (public), so no new exposure; just name it in the registration.
- **Cell-type-specific pseudobulk** (e.g. expression within DA neurons) needs the published per-cell labels. Our labels aren't good enough to define DA neurons for expression analysis. So:
  - send the option (b) request to LONI/DZNE now (per-cell barcode → published cell type table). Still non-blocking;
  - meanwhile, primary expression analyses use **all-cell pseudobulk with composition as covariates** (Table S3 proportions or %TH+). Cell-type pseudobulk becomes a later, secondary analysis if the table arrives.

### Notes on the gate
- **Wording for the registration:** r = 0.999 shows we **reproduce the published %TH+ measure** (same quantity, same data). It's a pipeline sanity check, not independent evidence that %TH+ measures DA yield. Describe it as a reproduction gate.
- **Control line:** the gate averages its 4 runs. That's fine for the gate, but don't average them in analyses. Those 4 runs (E8/E6 media, 3 batches) are the only direct estimate of batch/media and technical variation in %TH+. Keep them as separate runs for that purpose. Pre-specify which run to use if a single control value is ever needed.
- **%TH+ ≥1 UMI** reproduces the published measure but is the noisier definition. Keep ≥2 UMI as the pre-specified sensitivity analysis, as you have it.

### For the local session
1. Add to the registration draft: phenotype source = Table S3 (primary), our labels (sensitivity); %TH+ = reproduced published measure; control-line runs used for technical variance.
2. Next steps 2–4 in your list stand. For step 3 (day-0 bulk RNA), the positive-control gate should predict **our** per-line %TH+ from day-0 expression, with the published AUC (0.93) as the benchmark. Pre-specify the model and pass threshold before fitting.

---

## 2026-11-12 (local session): scRNA pipeline frozen, run on all 83 runs, validation gate PASSED

All planning-session steps 1–6 are done. The method was frozen **before** any real data was processed: tag [`scrn-v0.1.0`](https://github.com/xaviwho/cell-to-clinic/releases/tag/scrn-v0.1.0) (commit `702d623`).

### Changes to the planning session's script (all made before the freeze)
- **scanpy/anndata/pyarrow removed.** Windows Application Control on the analysis machine blocks their compiled dependencies (numba, zarr/numcodecs, pyarrow DLLs). The policy is not bypassed. `scripts/scrn_per_run.py` now uses only numpy, scipy, pandas and h5py:
  - own 10x `.h5` reader (Gene Expression features only; duplicate symbols made unique);
  - own `score_genes`: the same Seurat/scanpy algorithm (25 expression bins, 50 control genes per bin, seed 0), not bit-identical to scanpy;
  - outputs written as `.csv.gz` instead of parquet.
- **GBA1 is looked up as `GBA1` or `GBA`.** FOUNDIN-era Cell Ranger references name it `GBA`.
- **TH rule:** ≥1 UMI is primary (as planned); **≥2 UMI is a pre-specified sensitivity metric**, computed alongside (`frac_TH_pos_all_sens`, `frac_DA_neuron_sens`).
- QC thresholds and marker sets unchanged: ≥500 genes, ≥1000 UMIs, ≤20% mito, ≤8000 genes.
- **Gate pre-specified** (thresholds in the script): Pearson r between our per-line %TH+ and published per-line %TH+.
  - r ≥ 0.80: pass. 0.60–0.80: partial. < 0.60: fail.
  - The per-line comparator is **Table S1 "scRNA %TH+ cells"**, matched by PATNO. Table S3 holds cell-type proportions, not %TH+.
  - Secondary, not gating: our DA-neuron fraction vs Table S3 `totalDopa`.
  - New `scripts/scrn_gate.py` prints aggregates only.
- Tested on synthetic Cell Ranger files before the freeze: planted cell types recovered with 100% accuracy; gate script checked on fake tables.
- Minor fixes: error log now closed properly; peak RAM is recorded per run.

### Run
- Dry run found **83 runs** (as expected). Unpacked size 17 GB.
- 83/83 processed, **0 failures**. About 4 s per run, **≤0.93 GB peak RAM**, about 5 min total.

### Results (aggregates only)
| Item | Value |
|---|---|
| Runs / distinct lines | 83 / **80** (control line ×4 runs). The earlier "82" was wrong. Table S3 also has 83 rows / 80 distinct IDs. |
| Cells per run, raw (Cell Ranger filtered) | median 6,460 (IQR 5,130–7,480) |
| Cells per run after QC | median 5,420 (IQR 4,120–6,210); QC pass rate median 82% (IQR 77–87%) |
| %TH+ (≥1 UMI) | median 12.1% (IQR 9.4–17.3) |
| %TH+ (≥2 UMI, sensitivity) | median 6.1% (IQR 4.2–9.9) |
| Lines with <10% / <5% TH+ (≥1 UMI) | 26 / 2 of 80 |
| Broad compartments (median %) | Progenitor 60.6 · Other neuron 17.6 · DA neuron 9.8 · Proliferating 3.3 · Ependymal-like 3.2 · Unassigned 1.0 |

**Validation gate: PASS.**
- Primary: r = **0.999** (Spearman 0.999), n = 79 lines with a published value. All 79 matched; none missing from ours.
- Sensitivity (≥2 UMI): r = 0.979.
- Reading: published "scRNA %TH+ cells" is the fraction of cells with any TH UMI, and we reproduce it. **The 42.7 GB Seurat object is not needed for %TH+.**

**Secondary (not gating): DA-neuron fraction vs Table S3 `totalDopa`: r = 0.57** (Spearman 0.53), n = 80.
- Our broad marker-based labels do **not** reproduce the published cell-type clusters (immature + mature DA neurons, progenitor subtypes).
- **Caveat:** treat our cell-type labels (and cell-type pseudobulk) as provisional. %TH+ and all-cell pseudobulk are fine.
- If an aim needs published cell types, use Table S3 proportions directly (per line, public) or obtain the published cell metadata (option b).

### Cohort for day-65 scRNA (public Table S1, matched to our 80 lines)
| Group | Lines |
|---|---|
| Idiopathic PD | 28 |
| Genetic PD | 19: LRRK2 11, GBA 6 (incl. one E326K), SNCA 2 |
| **All PD** | **47** (confirms planning n) |
| Unaffected carriers | 22: GBA 10, LRRK2 10, LRRK2+GBA 1, SNCA 1 |
| Healthy controls | 8 (incl. the control line) |
| Prodromal / SWEDD | 2 / 1 |

### Prior exposure (update for the registration)
- Day-65 scRNA Cell Ranger matrices opened and summarised: %TH+, QC metrics, broad compartments, per-cell-type pseudobulk.
- Per-line values were compared with published Table S1/S3. No association with diagnosis, genotype or PRS was run, and none was looked at.
- **No PPMI clinical outcomes pulled.**
- The cohort counts above come from public Table S1 only.

### Next (local session)
1. Settle the phenotype set. %TH+ is validated. Should cell-type proportions use our labels or Table S3?
2. Decide pseudobulk vs cell-level modelling. All-cell pseudobulk per run is already in `data/derived/scrn/`.
3. Check bulk RNA (RNAB) headers for day-0 samples, for the day-0 → DA-yield positive-control gate.
4. Power simulation, then OSF filing.

### For the planning session
- Review the gate outcome and the secondary-comparison caveat. Should cell-type phenotypes come from Table S3 (published, public) rather than our re-annotation?

---

## 2026-11-12 (planning session): scRNA pipeline, no waiting on LONI

### Decision
- **Seurat object (open item 4): go with option (c)**, re-annotating from the Cell Ranger `.h5` files in Python. It fits in 31 GB RAM and needs nobody's reply. Asking LONI/DZNE for the published cell-level metadata (option b) stays useful as a cross-check, but nothing waits on it.
- The LONI email is no longer blocking. Send it when convenient; the ID-mapping question is dropped.

### Added
- `scripts/scrn_per_run.py`: per-run QC, marker-based cell-type annotation (DA neuron / other neuron / progenitor / proliferating / ependymal-like), %TH+, detection rates for key genes, and pseudobulk raw counts per cell type. Processes one run at a time, resumes if interrupted, writes only inside `data/`, and prints no IDs or per-run values. Tested end to end on synthetic Cell Ranger files (not on real data).
- `requirements.txt`.

### For the local session
1. **Freeze the parameters first.** Review the QC thresholds and marker sets at the top of the script with the user and settle two choices:
   - DA neuron rule: TH ≥ 1 UMI (current) vs ≥ 2 (more robust to ambient RNA).
   - QC cut-offs: ≥ 500 genes, ≥ 1000 UMIs, ≤ 20% mito, ≤ 8000 genes.

   Then commit and **tag** (e.g. `scrn-v0.1.0`) **before** running on real data, so the registration can show the rules were fixed in advance.
2. `pip install -r requirements.txt`; unpack only the SCRN CellRanger bundle into `data/unpacked/`.
3. `python scripts/scrn_per_run.py --in-dir data/unpacked --out-dir data/derived/scrn --dry-run`, which should report 83 runs. If not, fix the run discovery in `find_runs()` and log it here.
4. Run with `--limit 2`; record time and peak RAM per run here. Then run all.
5. Report back here, **aggregates only**:
   - runs processed / failed, and number of distinct lines (settles 80 vs 82);
   - distribution (median, IQR) of cells after QC and %TH+;
   - **validation gate:** correlation between our per-line %TH+ and the published Table S3 values (r and n only). If it's high, the Seurat object isn't needed.
6. Log the run as prior exposure: day-65 scRNA matrices opened and summarised; still no clinical outcomes.

---

## 2026-11-12: Data integrity check and structure review

### Done
- **Integrity check:** all 9 processed-data bundles (Project 150 release) were test-read end to end with `tar -tzf`. Every one returned exit code 0 with no errors, and the sizes match the server listing. **No re-download needed** before the Aspera account expires (~2026-12-11).
- File listings and READMEs were extracted to `data/listings/` and `data/readmes/`; both stay local. Nothing else has been unpacked yet.
- Added a `.gitignore` covering `data/` and genomic and single-cell file types.

| Bundle | Tar check | Entries | Contents (summary) |
|---|---|---|---|
| 150.1 GENO | OK | 194 | NeuroChip PLINK set (day 0 + day 65); per-sample CNV PDFs |
| 150.2 PROT | OK | 5 | TMT proteomics: 3 replicate CSVs, **10 lines only** |
| 150.4 METH | OK | 8 | EPIC normalised matrix, probe annotation, QC reports |
| 150.5 HICS | OK | 20 | HiCCUPS loop BEDPEs, **~10 lines** (day 0 / day 65) |
| 150.6 ATAC | OK | 293 | MACS2 peak BEDs, day 0 / 25 / 65 |
| 150.8 SCRN CellRanger | OK | 335 | 83 day-65 runs (filtered + raw `.h5`, web summaries) |
| 150.8 SCRN Seurat | OK | 3 | one integrated object with broad cell types (42.7 GB RDS) |
| 150.9 RNAB | OK | 10 | aggregated bulk RNA tables only (counts / CPM / TPM / VST, circRNA) |
| 150.10 RNAS | OK | 19 | exceRpt small-RNA summaries |

### Findings
- **Sample IDs:** file names encode the PPMI PATNO plus the CDI cell-line suffix, and timepoint and batch (README naming convention). No separate ID-mapping file is needed. The processed data can be joined directly to PPMI clinical data, so the "no outcomes before registration" firewall is procedural only and must be stated in the registration.
- **No sample metadata in the processed bundles.** Sample sheets sit in the RAW folders, which are outside the approval. `ATAC_BED_SAMPLENAMES.txt`, mentioned in the ATAC README, is not in the bundle. Diagnosis, genetic group and batch must come from public Table S1 (Bressan et al. 2023).
- **Line counts:**
  - Day-0 ATAC: 99 samples from 95 distinct lines. Registration wording: **94 donor lines + control line ×5 = 99 samples**.
  - Day-65 scRNA (Cell Ranger): 83 runs from **80 distinct lines** (79 donor lines + control line ×4: batches 1, 3, 5-E6, 5-E8). The earlier working figure was 82, so this needs reconciling with Table S1 and the Seurat metadata before n = 47 PD donors is final.
- **Proteomics (10 lines) and Hi-C (~10 lines)** are too small for donor-level association; at most they can support descriptive or secondary analyses.
- **Compute constraint:** the local machine has 31 GB RAM, and R and PLINK are not installed. The 42.7 GB compressed Seurat RDS will likely need >100 GB RAM to load.

### Open items / next steps
1. Unpack into the local data area. 878 GB is free, so space is not a constraint. Decide whether to unpack the Seurat RDS now.
2. Check the bulk RNA column headers for day-0 samples (counts only).
3. Reconcile the scRNA line count (80 vs 82) with Table S1 and the Seurat metadata.
4. Decide how to handle the Seurat object:
   - (a) use an approved larger-memory environment;
   - (b) request cell-level metadata (cell type, TH+, sample) from LONI / DZNE as a small table;
   - (c) re-annotate from the Cell Ranger `.h5` files in Python.

   This decision feeds the pseudobulk vs cell-level model choice.
5. Email LONI with these questions:
   - approved storage and analysis environment, including larger-memory compute;
   - cells per line;
   - Aspera extension if needed.

   Drop the ID-mapping question: the files are keyed by PATNO.
6. Finish the power simulation, settle the open decisions, then file the OSF pre-registration (secondary-data template, embargoed) and make a tagged GitHub/Zenodo release of the gate scripts.

### Prior exposure (for the registration)
Public paper and Tables S1/S3. Processed data: file listings and README files only. No data matrices have been opened or analysed, and no PPMI clinical outcomes have been pulled.

---

## 2026-11-11: Data access and download
- PPMI Tier 3 access approved for FOUNDIN-PD Project 150, processed data only (MJFF approval 2026-10-28).
- LONI Aspera access set up; account expires ~2026-12-11.
- All needed processed bundles downloaded 2026-11-11/12. Not downloaded:
  - single-cell ATAC (`150.7_SCAT*`): only if an aim needs it;
  - raw data: outside the approval;
  - the unpacked duplicate of the processed data.
- Only Project 150 processed data is in scope. Other server folders are visible but not approved. Tier 2 Project 233 (phosphoproteomics) would need its own approval.

## Governance rules (standing)
- No linking to PPMI clinical, imaging or SAA outcomes for FOUNDIN PATNOs until the OSF registration is filed.
- Data stays local in an access-restricted location; never upload it to cloud storage or GitHub.
- When using AI assistants: run scripts locally and share only summaries or structure, never participant-level rows or IDs.
