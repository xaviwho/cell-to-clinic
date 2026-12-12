# Cell-to-Clinic

**Gated linkage of iPSC-derived neuron phenotypes to Parkinson's disease progression.**

This project asks whether molecular phenotypes measured in iPSC-derived neurons are *associated with* how fast Parkinson's disease progresses in the donors who gave the cells. The cell data are the FOUNDIN-PD processed data (PPMI Project 150). The clinical data are those donors' longitudinal records in the Parkinson's Progression Markers Initiative (PPMI).

Every phenotype has to pass pre-specified quality gates (reproduction, stability, cell sufficiency, a positive control and coherence) before it is linked to any clinical outcome. A phenotype that fails a gate is reported as *not tested*, not as a null result. Both analyses were pre-registered on OSF before the clinical data were linked:

| Registration | OSF | What it tests |
|---|---|---|
| Cell-to-Clinic I | [osf.io/s6w9c](https://osf.io/s6w9c) | All-cell phenotypes (DA fraction, SNCA, OXPHOS, lysosome) against UPDRS III slope, DaTscan putamen SBR slope, CSF α-syn SAA status and NSD-ISS stage |
| Cell-to-Clinic II | [osf.io/4pzxa](https://osf.io/4pzxa) | The same questions restricted to dopaminergic (DA) neurons, with a stricter DA label and a genetic positive control (G-eQTL) |

> **Scope of the claims.** This is a test of association in an observational sample of 47 PD donors. No model is built for use on new donors, no out-of-sample performance is estimated, and an association does not imply that a phenotype causes or modifies progression. With this sample size only large correlations are detectable, so the tests mainly bound how large any association could be.

## Repository layout

| Path | Contents |
|---|---|
| `scripts/` | The analysis pipeline: single-cell QC and labels, phenotypes, pre-link gates, G-eQTL, the linkage models and the scripts that write the paper's numbers |
| `scripts/figures/` | Figure generators: hand-built SVG, converted to PDF with headless Edge |
| `tests/` | Checks on synthetic data only, including planted-effect tests of the mixed model and Satterthwaite degrees of freedom |
| `config/` | Phenotype definitions, PPMI column mapping and the MSigDB gene sets used for scoring |
| `results/` | **Aggregate** results only (JSON): estimates, CIs, gate verdicts and counts |
| `prereg/` | Working draft of the second registration (the registered text is on OSF) |
| `paper/` | IEEE J-BHI manuscript (LaTeX). `generated/` and `tables/` are written by scripts, never by hand |
| `ACTIVITY.md` | Dated log of every analysis step, deviation and failed version |

## Main pipeline

| Stage | Script |
|---|---|
| Single-cell QC, annotation and pseudobulk | `scrn_per_run.py`, `scrn_gate.py` |
| DA-neuron relabelling (registration II) | `da_relabel.py` |
| Phenotypes | `phenotypes.py` (all cells), `phenotypes_da.py` (DA neurons) |
| Pre-link gates | `gates_prelink.py`, `day0_gate_v2.py`, `jerber_reliability.py` |
| Genotype QC and G-eQTL | `geno_qc.py`, `eqtl_replication.py` |
| Clinical tables | `ppmi_load.py`, `prep_curated.py` |
| Linkage models (REML LMM, Satterthwaite df, TOST, BH) | `lmm.py`, `models.py`, `models_da.py` |
| Paper numbers and tables | `paper_c2c1.py`, `paper_c2c2.py` |

Scripts labelled **EXPLORATORY** or **POST HOC** in their docstrings (`exploratory*.py`, `explore_batch.py`, `eqtl_attrition.py`, `design_guide_v2.py`) were not part of a registration and are reported as such.

## Requirements

Python 3 with `numpy`, `scipy`, `pandas`, `h5py` and `openpyxl` (see `requirements.txt`). `statsmodels` is used only in one test, as a cross-check. The pipeline deliberately avoids scanpy/anndata, pyarrow and matplotlib, which are blocked by application control on the analysis machine. Figures are SVG converted with Microsoft Edge (`scripts/figures/svg2pdf.py`). The paper builds with `latexmk` and IEEEtran.

```bash
pip install -r requirements.txt
python -I tests/test_lmm.py                 # each test file runs on its own, synthetic data only
```

## Data access

**This repository contains no participant-level data.** FOUNDIN-PD and PPMI data are controlled-access and are used under the PPMI Data Use Agreement. They stay on the analysis machine under `data/`, which is git-ignored. To reproduce the analysis, apply for access through PPMI ([ppmi-info.org](https://www.ppmi-info.org/access-data-specimens)), then place the files under `data/` as the scripts expect. Everything committed here (`results/`, `ACTIVITY.md`, the paper) is aggregate: no participant IDs, cell-line numbers or per-line values.

The public reference dataset used for the stability gates is Jerber et al., *Nature Genetics* 2021 (CC-BY).

## Reproducibility

- Each analysis was frozen with a git tag before it saw the relevant data (for example `prereg-v1.0.1`, `prereg-II-v1.0.0`, `models-da-v1.0.0`, `g-eqtl-v1.1.0`). `git tag` lists them all.
- Failed versions are kept and reported, not overwritten (for example `g-eqtl-v1.0.0`).
- Deviations from the registrations are listed in the paper and in `ACTIVITY.md`.
- Every number in the paper is generated from `results/` by `scripts/paper_c2c1.py` and `scripts/paper_c2c2.py`.

### Building the paper

```bash
python -I scripts/paper_c2c1.py && python -I scripts/paper_c2c2.py      # numbers and tables
python -I scripts/figures/fig3_forest.py && python -I scripts/figures/fig5_forest.py
python -I scripts/figures/svg2pdf.py paper/figures/fig3_forest.svg paper/figures/fig5_c2c2_forest.svg
cd paper && latexmk -pdf main.tex
# Fig. 1 takes its equation numbers from the compiled paper:
python -I ../scripts/figures/fig1_system.py --aux main.aux
python -I ../scripts/figures/svg2pdf.py figures/fig1_system.svg && latexmk -pdf main.tex
```

## Acknowledgement

Data used in this project were obtained from the Parkinson's Progression Markers Initiative (PPMI) database and the Foundational Data Initiative for Parkinson's Disease (FOUNDIN-PD). PPMI is a public-private partnership funded by the Michael J. Fox Foundation for Parkinson's Research and funding partners. The analyses and conclusions here are the authors' own and have not been reviewed by PPMI or FOUNDIN-PD.
