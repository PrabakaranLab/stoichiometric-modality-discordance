# Step 2A: Proteome-Wide Empirical Validation of Theorems 1 & 3 Across Acute Drug-Perturbed Phosphoproteomes

**Working Study Title:** *Stoichiometric Sequestration Governs Inhibitor–Degrader Discordance and Biphasic Dose Paradoxes Across Signaling Networks*  
**Step 2A Scope:** Empirical validation of **Theorem 1** (ATP-competitive active-site shielding vs. allosteric kinase inhibition) and **Theorem 3 (3A & 3B)** (degree-2 rational sequestration transfer functions, acute biphasic dose–response curves, multisite $S_2 \to S_1 \to S_0$ cascades, and shared signaling hubs) across two public Kuster Lab TMT phosphoproteomics resources on PRIDE: **`PXD021836`** (Wiechmann et al., *ACS Chem. Biol.* 2021) and **`PXD037285` / `decryptM`** (Zecha et al., *Science* 2023).

![Figure 2: Empirical Validation of Stoichiometric Sequestration Paradoxes Across Acute Phosphoproteomes](figures/Figure2_decryptM_Validation.svg)

> [!IMPORTANT]
> **Headline Empirical Result:** Standard monotonic Hill-curve pipelines (`decryptM`) systematically misclassify **`98.65%` (`10,312 / 10,453`)** of statistically validated biphasic phosphopeptide dose–response curves (`98.79%` in the stringent $\ge 1.50\times$ tier) as `"unregulated"` (`""`). Replacing the 4-parameter Hill equation ($M_1$) with the 5-parameter degree-2 rational transfer function derived directly from **Theorem 3** ($M_2$) cuts median curve-fitting error nearly in half ($\text{RMSE}: 0.2873 \to 0.1507$, $R^2: 0.4298 \to 0.8371$), achieves an estimated **`0.12%` empirical false-discovery rate** (`1 / 50,000` false positives under parametric monotonic-null simulation), and generalizes **zero-parameter out-of-sample** across biological replicates ($p = 0.0135$) and across mass-spectrometry platforms (`MS2 -> MS3`, **`89.25%` win rate, paired $t = 19.098, p = 1.61 \times 10^{-52}$**).

---

## 1. Data Provenance, Schema Hygiene & Missing-Value Audit

All analyses were executed locally from primary PRIDE archives using deterministic pure-Python solvers (`curve_models.py` and `run_step2a_analysis.py`) and recorded in `results/step2a_summary_metrics.json`. Prior to statistical modeling, both datasets underwent strict schema, carry-over, localization, reporter-ion signal, and missing-channel hygiene audits:

| Resource | Cohort Scope & MS Mode | Raw Rows | Hygiene Exclusions (Exact Counts) | Final Clean Analytical Set |
| :--- | :--- | :---: | :--- | :---: |
| **`PXD021836`**<br>*(Wiechmann et al., 2021)* | `BT-474` breast cancer cells, 5 AKT inhibitors + DMSO (`TMT6`), $n=4$ biological replicates (`A1–A4`), **Orbitrap Fusion MS3** | `18,776` | `259` reverse/contaminants; `3,769` low localization probability (`< 0.75`); `399` missing reporter intensities | **`14,349`** Class I quantified phosphosites (per-replicate channel-sum normalized) |
| **`PXD037285` (`decryptM`)**<br>*(Zecha et al., 2023)* | `21` phosphoproteome `curves*.txt` tables (`50` cohorts across `7` PRIDE archives; `33` **Orbitrap SPS-MS3** + `14` MS2 valid cohorts) | `982,014` | **`179,602` (`18.3%`) unmodified carry-over peptides** lacking `(ph)`; `118,808` low ID confidence (`Min PEP > 0.01` or `Max Score < 40`); `10,573` low reporter signal (`Curve signal < signal_min` from `.toml`); `36,594` rows in `3` non-anchored/4-dose cohorts (`Rep::PD325901`, `MDAMB175_Pertuzumab`, `SKBR3_Lapatinib`); `184` rows with `< 8` valid doses or missing DMSO (`1,944 / 6,776,377 = 0.029%` missing channel slots) | **`636,253`** baseline-anchored multi-dose (`8–11` point) phosphopeptide curves across **`47` valid experiments** (`410,493` MS3 + `225,760` MS2) |

---

## 2. Empirical Test 1 — Validation of Theorem 1 (Active-Site Shielding vs. Allosteric Inhibition)

Head-to-head Orbitrap MS3 profiling in `BT-474` (`PXD021836`, $n=4$ biological replicates `A1–A4`) confirms **Theorem 1** quantitatively (**Figure 2A**):

- **`AKT2 pS458` (Target Kinase C-Terminal Tail):** ATP-competitive `AZD5363` induces **`1.656x` hyperphosphorylation** (`mean log2 FC = +0.707`, `95% CI: [+0.473, +0.940]`, $p = 0.0157$), whereas allosteric PH-domain inhibitor `MK-2206` induces **`0.242x` dephosphorylation** (`mean log2 FC = -2.095`, `95% CI: [-2.355, -1.682]`, $p = 0.0021$) — **opposite-signed Welch $t = +11.122$, $p = 7.08 \times 10^{-5}$**.
- **Concordant Downstream Catalysis & Cross-Pathway Relief:** Both `AZD5363` and `MK-2206` concordantly suppress every direct `AKT` substrate (`AKT1S1/PRAS40 pT246`: `0.196x` vs. `0.228x`; `FOXO3 pS253`: `0.231x` vs. `0.328x`; `CEP170 pS879`: `0.271x` vs. `0.379x`; `CEP170 pS1160`: `0.349x` vs. `0.476x`; `GSK3B pS9`: `0.656x` vs. `0.625x`; `RPS6KB1 pS389`: `0.209x` vs. `0.202x`; **`127` shared pathway sites `< 0.67x` across all 5 drugs**) and concordantly elevate `MAPK3/ERK1 pT202` (`1.493x` vs. `1.378x`) and `MAPK1/ERK2 pY187` (`1.409x` vs. `1.289x`).

---

## 3. Empirical Test 2 — Validation of Theorem 3 (`10,453` Biphasic Curves & the `98.7%` `decryptM` Blind Spot)

- **`10,453` Validated Biphasic Curves** (`4,520` Bell + `5,933` U-shape; `7,990` in interference-free SPS-MS3 = `1.946%` vs. `1.091%` in MS2) pass paired-endpoint anchoring, $\ge 2$ adjacent interior concentrations $\ge 1.20\times$, $\ge 1.35\times$ excursion, $\Delta\text{AIC}_{M_1 - M_2} \ge 6.0$, $R^2_{M_2} \ge 0.70$, single-curve $p_{\text{raw}} < 0.05$, and empirical-Bayes moderated BH-FDR $q_{\text{mod}} < 0.01$.
- **`98.65%` (`10,312 / 10,453`)** — and **`98.79%` (`6,145 / 6,220`)** in the stringent $\ge 1.50\times$ tier — were misclassified as `"unregulated"` by `decryptM`.
- **`50,000`-Curve Parametric Monotonic-Null Simulation ($M_1 + \mathcal{N}(0, s_{0,e}^2)$):** Only **`1 / 50,000`** false positives (`0.122%` estimated empirical FDR).
- **Model Fit Improvement:** $M_1$ Hill $\text{RMSE} = 0.2873 \to M_2$ Rational $\text{RMSE} = \mathbf{0.1507}$ (`-47.5%`), $R^2 = 0.4298 \to \mathbf{0.8371}$.
- **Flagship Cascades:** (i) Synchronized `MAP2K1/2 -> MAPK1 -> MAPK3` bell wave at `3–10 nM` Imatinib in `K562` (`4/4` missed by `decryptM`); (ii) Multi-replicate MS3 `SRC pY419 -> EGFR pY869` propagation at `1–3 nM` Dasatinib in `A431`; (iii) Intramolecular split on zero-missed-cleavage `ERBB2` (`GTPTAENPEYLGLDVPV`) in `BT-474 + Lapatinib` (`pY1248` `11x` down vs. `pT1240` `3.07x` bell surge).

---

## 4. Empirical Test 3 & Test 4 — Out-of-Sample Generalization & Structural Enrichments

- **Out-of-Sample Generalization:** Pure MS3 biological triplicates (`K562` `R1 -> R2 -> R3`, $n=16$): **`87.5%` win rate ($p = 0.0135$)**; Cross-platform `MS2 -> MS3` transfer ($n=279$): $\text{RMSE}\ 0.2553 \to \mathbf{0.2035}$, **`89.25%` win rate ($t = 19.098, p = 1.61 \times 10^{-52}$)**; `MS2` vs. `MS3` concordance $\text{OR} = \mathbf{11.083}$ ($p = 3.41 \times 10^{-217}$); `A431` quadruplicate recurrence $\text{OR} = \mathbf{5.768}$ ($p = 2.68 \times 10^{-106}$).
- **Theorem 3A ($S_2 \downarrow \implies S_1$ Bell Surge on Identical Peptide Sequence):** **`OR = 2.660`** (`95% CI: 1.758–4.025`, $p = 1.45 \times 10^{-6}$), strengthening to **`OR = 2.920`** (`95% CI: 1.715–4.970`, $p = 3.47 \times 10^{-5}$) on strictly fully cleaved (`Missed cleavages == 0`) peptides (`EIF4EBP2`, `CIC`, `MAPK14`, `EPHA2`, `NDRG1`, `MAF1`, `RIPK1`).
## 5. Scope & Analytical Distinctions (Specialist Reviewer Controls)

1. **Single-Acceptor Peptides vs. Multisite Peptidoform Conversion (`Theorem 3A`):** **`1,212 / 10,453` (`11.59%`)** of validated biphasic curves occur on peptides containing **literally only one `S/T/Y` residue** (e.g., `EGFR pY869` `LLGAEEKEY(ph)HAEGGK`), ruling out doubly phosphorylated peptidoform breakdown. On the identical `K562` TMT11-MS3 platform, `Dasatinib` suppresses `ERK1/2` purely monotonically (`1.00 -> 0.68 -> 0.52 -> 0.06x`), whereas `Imatinib` drives a `1.44–1.89x` surge across `4` `MEK1/2` + `ERK1/2` peptides. `Theorem 3A` (`OR = 2.92` at `Missed cleavages == 0`) is framed strictly as distributive $S_2 \to S_1 \to S_0$ intermediate flux.
2. **All Five AKT Inhibitors on `AKT2 pS458` (`PXD021836`):** `AZD5363` hyperphosphorylates `AKT2 pS458` (`1.656x`), while `GSK2110183` (`0.998x`), `Ipatasertib` (`0.954x`), and `GSK690693` (`0.788x`) preserve `pS458` near baseline—all contrasting with allosteric `MK-2206` (`0.242x`).
3. **Low-Dose Bell Surges vs. High-Dose U-Shapes:** Low-nanomolar bell surges (`4,520` curves) reflect on-target stoichiometric/conformational complexes, whereas `1–10 µM` U-shaped rebounds (`5,933` curves) combine network relief with secondary off-target polypharmacology.
4. **Replication Scope:** Out-of-sample generalization tests are anchored strictly on multi-replicate cohorts (`K562 + Dasatinib` `R1–R3` and `A431` `R1–R4`).

