# Stoichiometric Sequestration Governs Inhibitor–Degrader Discordance Across Kinase Networks

**Author:** Sudhakaran Prabakaran<sup>1,2</sup> (`s.prabakaran@northeastern.edu`)  
<sup>1</sup>NonExomics, Inc., 2 Simon Willard Road, Acton, MA 01720, USA  
<sup>2</sup>Department of Chemistry & Chemical Biology, College of Science, Northeastern University, 360 Huntington Avenue, Boston, MA 02115, USA  

---

## Overview

This repository contains the complete, deterministic, zero-proprietary-dependency Python 3 symbolic verification, empirical chemoproteomic curve-fitting, paired multi-omic causal propagation, pan-cancer nested cross-validation, processed Supplementary Datasets (S1–S6), and vector figure/manuscript rendering code for:

> **Prabakaran, S.** *Stoichiometric sequestration governs inhibitor–degrader discordance across kinase networks.* (2026).

Extending the mass-action denatured-observable framework of Prabakaran, Gunawardena & Sontag (*Biophys. J.* **106**, 2720–2728, 2014), we prove four exact theorems (**Theorems 1–4**) establishing that reversible catalytic inhibition ($\Delta I > 0$, $Lv_{\text{inhib}} = 0$) and targeted protein depletion via PROTACs or CRISPR ($\Delta E_T < 0$, $Lv_{\text{PROTAC}} \neq 0$) act on orthogonal stoichiometric conservation subspaces, and validate their quantitative predictions across seven public experimental repositories.

---

## Repository Structure

```text
├── theory/
│   ├── verify_theorems.py                    # Exact rational (Q) symbolic proofs, 10,000 Monte Carlo sweeps & Fig. 1
│   ├── Step1_Mathematical_Derivations.md     # Complete analytical derivations of Lemma 1 & Theorems 1–4
│   ├── figures/Figure1_Theorems_Overview.svg
│   └── results/verification_summary.json     # Supplementary Dataset S1
│
├── analysis/
│   ├── step2a_decryptm/                      # Acute Orbitrap MS3 & decryptM 636,253-curve analysis (Fig. 2)
│   │   ├── fetch_pxd021836_akt.py            # Downloads PRIDE PXD021836 (BT-474 AKT inhibitors, SPS-MS3)
│   │   ├── fetch_decryptm_curves.py          # Downloads PRIDE PXD037285 (decryptM phosphoproteome archives)
│   │   ├── unpack_and_audit.py               # Pre-modeling hygiene & baseline channel-variance audit
│   │   ├── curve_models.py                   # Golub–Pereyra variable projection for M0, Hill (M1), Rational (M2)
│   │   ├── run_step2a_analysis.py            # 6-gate empirical-Bayes discovery, 50k null FDR & MS2->MS3 transfer
│   │   ├── render_figure2.py                 # Generates Figure 2 SVG
│   │   └── results/                          # Supplementary Dataset S2 (validated_biphasic_curves.tsv, 10,453 curves)
│   │
│   ├── step2b_protac/                        # Paired PROTAC, parental inhibitor & mutant multi-omics (Fig. 3)
│   │   ├── fetch_step2b_data.py              # Downloads Zenodo 10510991 / OSF 3ay2w, PXD039012, PXD021265
│   │   ├── run_step2b_analysis.py            # AKT COSMOS CV, BTK-WT/T474I/L528W 2x2 Smyth eBayes, CDK6 OLS calibration
│   │   ├── render_figure3.py                 # Generates Figure 3 SVG
│   │   └── results/                          # Supplementary Dataset S3
│   │
│   └── step2c_depmap/                        # Pan-cancer AKT viability (25,254 wells), Dual-MS & Kinome Atlas (Fig. 4)
│       ├── fetch_step2c_data.py              # Downloads OSF us45v, DepMap 24Q2, PRISM 20Q2, ProCan DIA-MS & CCLE TMT/RPPA
│       ├── run_step2c_analysis.py            # Dose-resolved GI audit, Dual-MS Stouffer replication, 5-fold Nested Ridge CV
│       ├── audit_step2c_independent.py       # Independent reviewer audit verifying zero alias leakage & exact metrics
│       ├── render_figure4.py                 # Generates Figure 4 SVG
│       └── results/                          # Supplementary Datasets S4–S6
│
└── figures/                                  # Publication vector PDF & SVG Figures 1–4
    ├── Figure1_Theorems_Overview.{pdf,svg}
    ├── Figure2_decryptM_Validation.{pdf,svg}
    ├── Figure3_PROTAC_Inhibitor_Discordance.{pdf,svg}
    └── Figure4_PanCancer_DepMap_Validation.{pdf,svg}
```

---

## Requirements & Reproducibility

All verification, statistical modeling, cross-validation, and vector figure scripts are written in **standard Python 3 (>= 3.10)** using `numpy`/`scipy` where available for fast vectorized linear algebra in Step 2A (`curve_models.py`), while `theory/verify_theorems.py`, `run_step2b_analysis.py`, `run_step2c_analysis.py`, and `audit_step2c_independent.py` run purely on the **Python 3 standard library** (`fractions`, `math`, `csv`, `json`, `sqlite3`, `xml`).

### 1. Verify Exact Mathematical Proofs (Zero External Data Needed)
```bash
python3 theory/verify_theorems.py
```

### 2. Run Independent Audit on Processed Outputs
```bash
python3 analysis/step2c_depmap/audit_step2c_independent.py
```

### 3. Full End-to-End Reproduction from Primary Public Archives
```bash
# Step 2A: Acute Phosphoproteomics (PRIDE PXD021836 & decryptM PXD037285)
python3 analysis/step2a_decryptm/fetch_pxd021836_akt.py
python3 analysis/step2a_decryptm/fetch_decryptm_curves.py
python3 analysis/step2a_decryptm/unpack_and_audit.py
python3 analysis/step2a_decryptm/run_step2a_analysis.py
python3 analysis/step2a_decryptm/render_figure2.py

# Step 2B: Paired PROTAC / Inhibitor / Mutant Multi-Omics (AKT, BTK, CDK6)
python3 analysis/step2b_protac/fetch_step2b_data.py
python3 analysis/step2b_protac/run_step2b_analysis.py
python3 analysis/step2b_protac/render_figure3.py

# Step 2C: Pan-Cancer Viability, Dual-MS Biomarkers & 285-Drug Kinome Atlas
python3 analysis/step2c_depmap/fetch_step2c_data.py
python3 analysis/step2c_depmap/run_step2c_analysis.py
python3 analysis/step2c_depmap/render_figure4.py
python3 analysis/step2c_depmap/audit_step2c_independent.py
```

---

## Public Data Accessions

- **PRIDE PXD021836:** BT-474 Orbitrap SPS-MS3 clinical AKT inhibitor phosphoproteomics (Wiechmann *et al.*, *ACS Chem. Biol.* 2021)
- **PRIDE PXD037285:** decryptM 47-experiment dose–response phosphoproteomics (Zecha *et al.*, *Science* 2023)
- **Zenodo 10510991 / OSF 3ay2w / PRIDE PXD036614:** MOLT4 AKT PROTAC vs. GDC-0068 multi-omics & COSMOS ensembles (Erickson *et al.*, *Sci. Signal.* 2024)
- **PRIDE PXD039012:** Isogenic BTK-WT / T474I / L528W pirtobrutinib TMTpro 16-plex pY proteomics (Montoya *et al.*, *Science* 2024)
- **PRIDE PXD021265:** 5-arm MM1.S CDK6 PROTAC vs. palbociclib global & phosphoproteomics (Ng *et al.*, *Nat. Commun.* 2022)
- **OSF us45v:** 25,254-well Day-0-calibrated pan-cancer AKT screen across 302 human cancer cell lines (Erickson *et al.*, *Sci. Signal.* 2024)
- **DepMap 24Q2 (Figshare+ 25880521), PRISM 20Q2 (Figshare 20564034), Sanger ProCan DIA-MS, Broad CCLE TMT-MS (EH3459), & CCLE RPPA (EH3083)**

---

## License

Released under the [MIT License](LICENSE).
