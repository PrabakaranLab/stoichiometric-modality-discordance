# Stoichiometric sequestration governs inhibitor–degrader discordance across kinase networks

Sudhakaran Prabakaran  
NonExomics, Inc., Acton, MA 01720, USA  
Department of Chemistry & Chemical Biology, Northeastern University, Boston, MA 02115, USA  
Correspondence: `s.prabakaran@northeastern.edu`

## Overview

This repository contains the symbolic verification scripts, dose-response curve-fitting routines, multi-omic network cross-validation code, processed supplementary tables, and `matplotlib` figure-generation scripts for *Stoichiometric sequestration governs inhibitor–degrader discordance across kinase networks*.

Building on the mass-action denatured-observable formulation of Prabakaran, Gunawardena, and Sontag (*Biophys. J.* 106:2720–2728, 2014), the code verifies Theorems 1–4 over exact rational arithmetic (`fractions.Fraction`) and tests their empirical predictions across seven public chemoproteomic, transcriptomic, and pan-cancer screening datasets.

## Repository layout

- `theory/verify_theorems.py` — Exact rational ($\mathbb{Q}$) Gaussian elimination checks of Lemma 1 and Theorems 1–4, 10,000-draw parameter sweeps, and ODE trajectories (`theory/results/verification_summary.json`, Dataset S1).
- `analysis/step2a_decryptm/` — Filtering and Golub–Pereyra variable-projection fitting of constant ($M_0$), four-parameter Hill ($M_1$), and degree-2 rational ($M_2$) models across PRIDE `PXD021836` and 47 `decryptM` experiments (`PXD037285`; `results/validated_biphasic_curves.tsv`, Dataset S2).
- `analysis/step2b_protac/` — Paired degrader, inhibitor, and isogenic mutant analyses for AKT (`Zenodo 10510991`, `OSF 3ay2w`, `PXD036614`), BTK (`PXD039012`), and CDK6 (`PXD021265`), including 5-fold cross-validation on the inhibitor-only COSMOS network (`results/`, Dataset S3).
- `analysis/step2c_depmap/` — Dose-resolved Day-0 growth-inhibition analysis across 302 cancer cell lines (`OSF us45v`), dual-cohort proteomics meta-analysis (`ProCan DIA-MS` and `CCLE TMT-MS`), nested 5-fold multi-block Ridge cross-validation, independent audit checks (`audit_step2c_independent.py`), and 285-inhibitor `PRISM` vs. `Chronos` CRISPR concordance (`results/`, Datasets S4–S6).
- `figures/make_figures.py` — Generates `Figures 1–4` (`PDF` and `SVG`) from the analytical solvers and processed result tables.

## Reproducing checks and figures

Verify all exact rational ($\mathbb{Q}$) symbolic identities and parameter sweeps (Python 3.10+ standard library):

```bash
python3 theory/verify_theorems.py
```

Run the independent statistical audit on the processed pan-cancer tables:

```bash
python3 analysis/step2c_depmap/audit_step2c_independent.py
```

Regenerate Figures 1–4 (`matplotlib` and `numpy`):

```bash
python3 figures/make_figures.py
```

To re-download raw public archives and rerun the full processing pipelines from scratch, run the `fetch_*.py` and `run_step2*_analysis.py` scripts in `analysis/step2a_decryptm/`, `analysis/step2b_protac/`, and `analysis/step2c_depmap/`.

## Public data sources

- PRIDE: `PXD021836` (Wiechmann et al., 2021), `PXD037285` (Zecha et al., 2023), `PXD036614` (Erickson et al., 2024), `PXD039012` (Montoya et al., 2024), `PXD021265` (Ng et al., 2022).
- Zenodo / OSF: `10510991`, `3ay2w`, `mx4u3`, `us45v` (Erickson et al., 2024).
- Figshare / DepMap / Sanger: `25880521` (DepMap Public 24Q2), `20564034` (PRISM Secondary 20Q2), Sanger Cell Model Passports ProCan-DepMapSanger DIA-MS (Gonçalves et al., 2022), Broad CCLE TMT10-MS3 (Nusinow et al., 2020), and CCLE RPPA 19Q3 (Ghandi et al., 2019).

## License

MIT License ([LICENSE](LICENSE)).
