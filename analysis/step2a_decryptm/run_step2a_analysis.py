#!/usr/bin/env python3
"""
Step 2A Comprehensive Empirical Validation Pipeline:
  1. Schema Hygiene & Missing-Value Audit across all 21 decryptM (PXD037285) curve tables
     (982,014 raw rows; 50 experiment cohorts; 47 valid anchored multi-dose cohorts)
     and Wiechmann et al. (PXD021836) MS3 TMT6 table (18,776 rows; 14,349 Class I sites).
  2. Empirical Test 1 (Theorem 1 — Occupancy/Shielding vs. Allosteric Discordance):
     - PXD021836 (BT-474, n=4 MS3 biological replicates): ATP-competitive AKT inhibitors
       (AZD5363, GSK2110183, GSK690693, Ipatasertib) vs. allosteric MK-2206 on target AKT2
       vs. canonical/validated direct AKT substrates and cross-pathway ERK1/2.
     - PXD037285 (decryptM 10-dose curves): Opposite-signed & biphasic target/pathway shifts.
  3. Empirical Test 2 (Theorem 3 — Proteome-Wide Biphasic Discovery & decryptM Blind Spot):
     - Fits M0 (Constant Null), M1 (4-Parameter Monotonic Hill), and M2 (5-Parameter
       Degree-2 Rational Sequestration Transfer Function from Theorems 1b, 3A, 3B).
     - Applies paired-endpoint anchoring, >=2 adjacent interior concentrations,
       Smyth (2004) empirical-Bayes moderated nested F-test (d0 = 15 prior df anchored to
       each experiment's empirical baseline channel-noise variance s0^2) with proteome-wide
       Benjamini-Hochberg FDR q_mod < 0.01, unmoderated p_F < 0.05, delta-AIC >= 6.0,
       and R2_M2 >= 0.70, plus a 50,000-curve parametric monotonic-null simulation audit.
  4. Empirical Test 3 (Cross-Replicate Out-of-Sample Generalization & MS2-vs-MS3 Validation):
     - K562 Dasatinib MS3 Biological Triplicates: strict Train (R1) -> Validation (R2) ->
       Held-Out Test (R3).
     - K562 Dasatinib Cross-Platform Transfer: Train (MS2 R1..R3) -> Held-Out Test (MS3 R1..R3).
     - A431 Quadruplicates (Dasatinib, Gefitinib, Afatinib, MS3): replicate recurrence across
       R1+R2 vs R3+R4 and Train (R1+R2) -> Validation (R3) -> Held-Out Test (R4).
  5. Empirical Test 4 (Mechanistic Structural Enrichment — Testing Theorems 3A & 3B):
     - Tests enrichment of validated biphasic curves on multisite phosphopeptides
       (Phospho (STY) >= 2, overall, zero-missed-cleavage Missed cleavages == 0, and vs.
       monotonically regulated peptides) and canonical kinase/phosphatase/adaptor hubs.
"""

import csv
import json
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from curve_models import (
    DoseGridSolver,
    benjamini_hochberg,
    bootstrap_ci_mean,
    compute_aic_bic,
    f_dist_sf,
    fisher_exact_two_sided,
    one_sample_t_test,
    predict_m1,
    predict_m2,
    welch_t_test,
)

csv.field_size_limit(10_000_000)

OUT_DIR = os.path.join(SCRIPT_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# Curated Human Kinome / Phosphatome / Signaling Adaptor Hub Gene Set
# ---------------------------------------------------------------------------

SIGNALING_HUB_PREFIXES = (
    "MAPK", "MAP2K", "MAP3K", "MAP4K", "AKT", "PIK3", "MTOR", "RPS6K", "PRKA", "PRKC",
    "PRKG", "CDK", "CDKL", "CAMK", "MARK", "SIK", "STK", "NEK", "PLK", "AURK", "CHEK",
    "WEE", "GSK3", "CSNK", "DYRK", "CLK", "SRPK", "HIPK", "PAK", "ROCK", "CIT", "DMPK",
    "LATS", "MAST", "PDPK", "SGK", "ULK", "TBK", "IKBK", "RIPK", "IRAK", "JAK", "TYK",
    "SRC", "YES", "FYN", "LYN", "HCK", "FGR", "LCK", "BLK", "ABL", "ARG", "BTK", "ITK",
    "TEC", "BMX", "SYK", "ZAP70", "FAK", "PTK", "FER", "FES", "CSK", "MATK", "TNK",
    "EGFR", "ERBB", "FGFR", "PDGFR", "VEGFR", "KDR", "FLT", "KIT", "MET", "MST1R",
    "IGF1R", "INSR", "ALK", "ROS1", "RET", "NTRK", "EPHA", "EPHB", "AXL", "MERTK", "TYRO3",
    "TIE", "TEK", "DDR", "ROR", "MUSK", "BRAF", "RAF1", "ARAF", "KSR",
    # Protein phosphatases (shared demodifying enzymes in Theorem 3B)
    "PTPN", "PTPR", "DUSP", "CDC25", "PPP1", "PPP2", "PPP3", "PPP4", "PPP5", "PPP6",
    "PPM1", "PDP", "PHLPP", "PTEN", "INPP", "SYNJ", "SHIP", "SSH", "CTDSP", "EYA",
    # Canonical SH2/PTB/scaffold signaling adaptors
    "GAB1", "GAB2", "GRB2", "GRB7", "GRB10", "GRB14", "SOS1", "SOS2", "SHC1", "SHC2",
    "SHC3", "IRS1", "IRS2", "CRK", "CRKL", "NCK1", "NCK2", "CBL", "CBLB", "STAT1",
    "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6", "AKT1S1", "TSC1", "TSC2",
    "RPTOR", "RICTOR", "VAV1", "VAV2", "VAV3", "PLCG1", "PLCG2", "DOK1", "DOK2", "PXN",
)


def is_signaling_hub(gene_names_str: str) -> bool:
    if not gene_names_str:
        return False
    for g in gene_names_str.split(";"):
        g = g.strip().upper()
        if g and any(g.startswith(pref) for pref in SIGNALING_HUB_PREFIXES):
            return True
    return False


# ---------------------------------------------------------------------------
# Exact TOML-Verified Experiment Metadata Registry for PXD037285 (decryptM)
# ---------------------------------------------------------------------------

def build_experiment_registry():
    # Tuple: (channels, doses_raw, unit, quant, min_curve_signal, valid_anchored_series, excl_reason)
    desc_11_nm = (
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
        [10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 1.0, 0.0, 0.0],
        "nM", "ms2", 8.0, True, None
    )
    asc_11_nm_ms3 = (
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
        [0.0, 0.03, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 10000.0],
        "nM", "ms3", 12.0, True, None
    )
    combi_single_ms3 = (
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
        [30000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 0.0],
        "nM", "ms3", 7.5, True, None
    )
    combi_pair_ms3 = (
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
        [10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 1.0, 0.0],
        "nM", "ms3", 7.5, True, None
    )
    das_trip_ms2 = (
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
        [100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.0],
        "nM", "ms2", 12.0, True, None
    )
    das_trip_ms3 = (
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
        [100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.0],
        "nM", "ms3", 12.0, True, None
    )

    return {
        "10_Kinase_Inhibitors_Curves/10_Kinase_Inhibitors__Phosphoproteome__curves_2KI.txt": {
            "*": desc_11_nm
        },
        "10_Kinase_Inhibitors_Curves/10_Kinase_Inhibitors__Phosphoproteome__curves_6KI.txt": {
            "*": desc_11_nm
        },
        "10_Kinase_Inhibitors_Curves/10_Kinase_Inhibitors__Phosphoproteome__curves_Rep.txt": {
            "ddPTM_A549_Dasatinib_60min_R1": desc_11_nm,
            "ddPTM_A549_Refametinib_60min_R1": desc_11_nm,
            "ddPTM_A549_Staursporin_60min_R1": desc_11_nm,
            "ddPTM_A549_PD325901_60min_R1": (
                [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
                [0.0, 1.0, 10.0, 100.0, 0.0, 1.0, 10.0, 100.0, 1.0, 10.0, 100.0],
                "nM", "ms2", 8.0, False,
                "Excluded: 4-concentration technical repeat [0, 1, 10, 100 nM], not a 10-dose curve"
            ),
        },
        "3_EGFR_Inhibitors_Curves/3_EGFR_Inhibitors__Phosphoproteome__curves.txt": {
            "*": asc_11_nm_ms3
        },
        "BCRABL_Inhibitors_Curves/BCRABL_Inhibitors__Phosphoproteome__curves.txt": {
            "*": asc_11_nm_ms3
        },
        "Combination_Treatments_Selumetinib_MK2206_Curves/Combination_Treatments_Selumetinib_MK2206__Phosphoproteome__curves_MK2206.txt": {
            "*": combi_single_ms3
        },
        "Combination_Treatments_Selumetinib_MK2206_Curves/Combination_Treatments_Selumetinib_MK2206__Phosphoproteome__curves_Selumetinib.txt": {
            "*": combi_single_ms3
        },
        "Combination_Treatments_Selumetinib_MK2206_Curves/Combination_Treatments_Selumetinib_MK2206__Phosphoproteome__curves_Selumetinib_MK2206_12.txt": {
            "*": combi_pair_ms3
        },
        "Combination_Treatments_Selumetinib_MK2206_Curves/Combination_Treatments_Selumetinib_MK2206__Phosphoproteome__curves_Selumetinib_MK2206_31.txt": {
            "*": combi_pair_ms3
        },
        "Dasatinib_Triplicates_Curves/Dasatinib_Triplicates__Phosphoproteome_MS2__curves.txt": {
            "*": das_trip_ms2
        },
        "Dasatinib_Triplicates_Curves/Dasatinib_Triplicates__Phosphoproteome_MS3__curves.txt": {
            "*": das_trip_ms3
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_BT474_Lapatinib.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 8, 9, 10], [10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 3.0, 1.0, 0.0], "nM", "ms3", 12.0, True, None)
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_BT474_Pertuzumab.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [100000.0, 30000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 0.0], "ng/ml", "ms3", 12.0, True, None)
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_BT474_Trastuzumab.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [100000.0, 30000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 0.0], "ng/ml", "ms3", 12.0, True, None)
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_MDAMB175_Lapatinib.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 1.0, 0.0], "nM", "ms3", 12.0, True, None)
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_MDAMB175_Pertuzumab.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9], [100000.0, 30000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0], "ng/ml", "ms3", 12.0, False,
                  "Excluded from baseline-anchored shape test: DMSO channel 10 (0 ng/ml) dropped in TOML")
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_MDAMB175_Trastuzumab.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [100000.0, 30000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 0.0], "ng/ml", "ms3", 12.0, True, None)
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_SKBR3_Lapatinib.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9], [10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 1.0], "nM", "ms3", 12.0, False,
                  "Excluded from baseline-anchored shape test: DMSO channel 10 (0 nM) dropped in TOML")
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_SKBR3_Pertuzumab.txt": {
            "*": ([1, 2, 4, 5, 6, 7, 8, 9, 10], [100000.0, 30000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 0.0], "ng/ml", "ms3", 12.0, True, None)
        },
        "HER2_Inhibitors_Curves/HER2_Inhibitors__Phosphoproteome__curves_SKBR3_Trastuzumab.txt": {
            "*": ([1, 3, 4, 5, 6, 7, 8, 9, 10], [100000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 0.0], "ng/ml", "ms3", 12.0, True, None)
        },
        "SHP099_Inhibitor_Curves/SHP099_Inhibitor__Phosphoproteome__curves.txt": {
            "*": ([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [100000.0, 30000.0, 10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0, 0.0], "nM", "ms3", 12.0, True, None)
        },
    }


DRUG_MECHANISM_CLASS = {
    "MK2206": ("Allosteric Kinase Inhibitor (PH-domain)", "AKT1/2/3"),
    "PD325901": ("Type III Allosteric Kinase Inhibitor", "MAP2K1/2 (MEK1/2)"),
    "Refametinib": ("Type III Allosteric Kinase Inhibitor", "MAP2K1/2 (MEK1/2)"),
    "Selumetinib": ("Type III Allosteric Kinase Inhibitor", "MAP2K1/2 (MEK1/2)"),
    "SelumetinibMK2206-1to2": ("Allosteric Combination (MEK + AKT)", "MAP2K1/2 + AKT1/2"),
    "SelumetinibMK2206-3to1": ("Allosteric Combination (MEK + AKT)", "MAP2K1/2 + AKT1/2"),
    "AZD8055": ("ATP-Competitive Kinase Inhibitor", "MTOR (mTORC1/2)"),
    "Pictilisib": ("ATP-Competitive Lipid Kinase Inhibitor", "PIK3CA/B/D/G"),
    "Dactolisib": ("Dual ATP-Competitive PI3K/mTOR Inhibitor", "PIK3CA/MTOR"),
    "Dasatinib": ("Type I ATP-Competitive Kinase Inhibitor", "ABL1 / SRC / Eph"),
    "Imatinib": ("Type II (DFG-out) ATP-Competitive Inhibitor", "ABL1 (BCR-ABL)"),
    "Gefitinib": ("Reversible Type I ATP-Competitive RTK Inhibitor", "EGFR"),
    "Afatinib": ("Covalent Irreversible RTK Inhibitor", "EGFR / ERBB2"),
    "Lapatinib": ("Type I.5 (Inactive-Conformation) RTK Inhibitor", "ERBB2 / EGFR"),
    "Nintedanib": ("ATP-Competitive Multi-RTK Inhibitor", "FGFR / VEGFR / PDGFR"),
    "Tideglusib": ("Non-ATP-Competitive Thiadiazolidinone Inhibitor", "GSK3A/B"),
    "Staursporin": ("Broad-Spectrum ATP-Competitive Kinase Inhibitor", "Pan-Kinome"),
    "Pertuzumab": ("Extracellular Dimerization-Blocking Antibody", "ERBB2 (Domain II)"),
    "Trastuzumab": ("Extracellular Receptor-Targeting Antibody", "ERBB2 (Domain IV)"),
    "SHP099": ("Allosteric Tunnel-Locking Phosphatase Inhibitor", "PTPN11 (SHP2)"),
}


def parse_exp_meta(exp_name: str):
    parts = exp_name.split("_")
    cell = parts[1] if len(parts) > 1 else "?"
    if cell == "A459":
        cell = "A549"  # Documented spelling typo in Combination/SHP099 TOML ('A459' = A549)
    drug = parts[2] if len(parts) > 2 else "?"
    t_str = parts[3] if len(parts) > 3 else "?"
    rep = parts[4] if len(parts) > 4 else "R1"
    mech, target = DRUG_MECHANISM_CLASS.get(drug, ("Kinase/Signaling Inhibitor", "?"))
    return cell, drug, t_str, rep, mech, target


# ---------------------------------------------------------------------------
# Part 1: PXD021836 (Wiechmann et al. 2021) MS3 TMT6 AKT Modality Analysis
# ---------------------------------------------------------------------------

def analyze_pxd021836_akt(pxd_dir: str):
    ps_path = os.path.join(pxd_dir, "extracted_tmt", "txt__Phospho (STY)Sites.txt")
    reps = ["A1", "A2", "A3", "A4"]
    ch_labels = [
        "DMSO (Control)",
        "AZD5363 (ATP-comp.)",
        "GSK2110183 (ATP-comp.)",
        "GSK690693 (ATP-comp.)",
        "Ipatasertib (ATP-comp.)",
        "MK-2206 (Allosteric)",
    ]

    total_rows = contaminant_or_rev = low_loc_prob = missing_all_reps = valid_sites = 0
    sums = {r: [0.0] * 6 for r in reps}
    raw_rows = []

    with open(ps_path, "r", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in f:
            total_rows += 1
            parts = line.rstrip("\n").split("\t")
            if parts[idx["Reverse"]] == "+" or parts[idx["Potential contaminant"]] == "+":
                contaminant_or_rev += 1
                continue
            for r in reps:
                for ch in range(6):
                    s_val = 0.0
                    for m in (1, 2, 3):
                        v_str = parts[idx[f"Reporter intensity corrected {ch} {r}___{m}"]]
                        if v_str:
                            s_val += float(v_str)
                    sums[r][ch] += s_val
            raw_rows.append(parts)

    norm_factors = {r: [x / (sum(s) / 6.0) for x in s] for r, s in sums.items()}

    key_markers = [
        ("AKT2", "S", "415", "AKT2 pS458 (C-term tail)", "Target Kinase (AKT)"),
        ("AKT2", "T", "408", "AKT2 pT451 (Turn motif)", "Target Kinase (AKT)"),
        ("AKT1", "S", "67", "AKT1 pS129 (Linker)", "Target Kinase (AKT)"),
        ("AKT1S1", "T", "266", "AKT1S1/PRAS40 pT246", "Direct AKT Substrate"),
        ("FOXO3", "S", "253", "FOXO3 pS253", "Direct AKT Substrate"),
        ("GSK3B", "S", "9", "GSK3B pS9", "Direct AKT Substrate"),
        ("CEP170;PLIN5", "S", "1160", "CEP170 pS1160", "Validated Novel AKT Substrate"),
        ("CEP170", "S", "879", "CEP170 pS879", "Validated Novel AKT Substrate"),
        ("FAM83H", "S", "1025", "FAM83H pS1025", "Validated Novel AKT Substrate"),
        ("ULK1", "S", "450", "ULK1 pS450", "Validated Novel AKT Substrate"),
        ("CHEK1", "S", "186", "CHEK1 pS280 (iso S186)", "Direct AKT Substrate"),
        ("RPS6KB1", "S", "399", "RPS6KB1/p70S6K pS389", "Downstream mTORC1/S6K"),
        ("RPS6", "S", "236", "RPS6 pS236", "Downstream mTORC1/S6K"),
        ("MAPK1", "T", "185", "MAPK1/ERK2 pT185", "Cross-Pathway Relief (ERK)"),
        ("MAPK1", "Y", "187", "MAPK1/ERK2 pY187", "Cross-Pathway Relief (ERK)"),
        ("MAPK3", "T", "202", "MAPK3/ERK1 pT202", "Cross-Pathway Relief (ERK)"),
        ("MAPK3", "Y", "204", "MAPK3/ERK1 pY204", "Cross-Pathway Relief (ERK)"),
    ]
    marker_lookup = {(g, aa, pos): (label, role) for g, aa, pos, label, role in key_markers}
    marker_results = {}
    all_five_down_count = 0
    discordant_akt_vs_allosteric = 0

    for parts in raw_rows:
        prob = float(parts[idx["Localization prob"]] or 0.0)
        if prob < 0.75:
            low_loc_prob += 1
            continue
        rep_log2 = {ch: [] for ch in range(1, 6)}
        rep_lin = {ch: [] for ch in range(1, 6)}
        for r in reps:
            v0 = sum(float(parts[idx[f"Reporter intensity corrected 0 {r}___{m}"]] or 0.0) for m in (1, 2, 3)) / norm_factors[r][0]
            if v0 <= 0.0:
                continue
            for ch in range(1, 6):
                vc = sum(float(parts[idx[f"Reporter intensity corrected {ch} {r}___{m}"]] or 0.0) for m in (1, 2, 3)) / norm_factors[r][ch]
                if vc > 0.0:
                    ratio = vc / v0
                    rep_lin[ch].append(ratio)
                    rep_log2[ch].append(math.log2(ratio))

        if max(len(v) for v in rep_log2.values()) == 0:
            missing_all_reps += 1
            continue
        valid_sites += 1

        if all(len(rep_lin[ch]) >= 3 and (sum(rep_lin[ch]) / len(rep_lin[ch])) < 0.67 for ch in range(1, 6)):
            all_five_down_count += 1

        if len(rep_log2[1]) >= 3 and len(rep_log2[5]) >= 3:
            m1_l2 = sum(rep_log2[1]) / len(rep_log2[1])
            m5_l2 = sum(rep_log2[5]) / len(rep_log2[5])
            if (m1_l2 > math.log2(1.35) and m5_l2 < -math.log2(1.35)) or (m1_l2 < -math.log2(1.35) and m5_l2 > math.log2(1.35)):
                _, p_w = welch_t_test(rep_log2[1], rep_log2[5])
                if p_w < 0.05:
                    discordant_akt_vs_allosteric += 1

        gn = parts[idx["Gene names"]]
        aa = parts[idx["Amino acid"]]
        pos = parts[idx["Positions within proteins"]].split(";")[0]
        key = (gn, aa, pos)
        if key in marker_lookup:
            label, role = marker_lookup[key]
            ch_stats = {}
            for ch in range(1, 6):
                l2s = rep_log2[ch]
                lins = rep_lin[ch]
                mean_l2, ci_lo, ci_hi = bootstrap_ci_mean(l2s, n_boot=2000, seed=100 + ch)
                t_st, p_val = one_sample_t_test(l2s, 0.0)
                ch_stats[ch_labels[ch]] = {
                    "n_reps": len(l2s),
                    "mean_linear_ratio": round(sum(lins) / len(lins), 4) if lins else None,
                    "rep_linear_ratios": [round(x, 4) for x in lins],
                    "mean_log2_fc": round(mean_l2, 4),
                    "ci95_log2": [round(ci_lo, 4), round(ci_hi, 4)],
                    "t_stat": round(t_st, 3),
                    "p_value": p_val,
                }
            t_1v5, p_1v5 = welch_t_test(rep_log2[1], rep_log2[5])
            marker_results[label] = {
                "gene": gn,
                "site": f"{aa}{pos}",
                "role": role,
                "localization_prob": round(prob, 4),
                "sequence_window": parts[idx["Sequence window"]].split(";")[0][10:21],
                "channels": ch_stats,
                "azd5363_vs_mk2206_welch_t": round(t_1v5, 3),
                "azd5363_vs_mk2206_p": p_1v5,
            }

    return {
        "hygiene": {
            "total_rows": total_rows,
            "contaminant_or_reverse_dropped": contaminant_or_rev,
            "low_localization_prob_dropped_lt_0_75": low_loc_prob,
            "missing_reporter_intensities_dropped": missing_all_reps,
            "class_I_quantified_sites_kept": valid_sites,
            "replicate_channel_sum_norm_factors": {
                r: [round(x, 4) for x in norm_factors[r]] for r in reps
            },
        },
        "shared_akt_pathway_downregulated_all5_drugs": all_five_down_count,
        "opposite_signed_azd5363_vs_mk2206_sites_p05": discordant_akt_vs_allosteric,
        "markers": marker_results,
    }


# ---------------------------------------------------------------------------
# Main Pipeline
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    project_root = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
    extracted_root = os.path.join(project_root, "data", "decryptm", "extracted")
    pxd021836_dir = os.path.join(project_root, "data", "pxd021836_akt")

    print("[1/5] Analyzing PXD021836 (BT-474 MS3 TMT6 head-to-head AKT inhibitor modalities)...")
    pxd021836_summary = analyze_pxd021836_akt(pxd021836_dir)
    akt2_res = pxd021836_summary["markers"].get("AKT2 pS458 (C-term tail)", {})
    print(f"      Class I quantified phosphosites: {pxd021836_summary['hygiene']['class_I_quantified_sites_kept']}")
    if akt2_res:
        print(f"      AKT2 pS458 AZD5363 vs MK-2206 Welch t = {akt2_res['azd5363_vs_mk2206_welch_t']}, p = {akt2_res['azd5363_vs_mk2206_p']:.3e}")

    print("[2/5] Scanning all 21 decryptM (PXD037285) tables, auditing hygiene & fitting M0/M1/M2...")
    registry = build_experiment_registry()
    solver_cache = {}

    def get_solver(dose_tuple):
        if dose_tuple not in solver_cache:
            solver_cache[dose_tuple] = DoseGridSolver(dose_tuple)
        return solver_cache[dose_tuple]

    hygiene_counts = Counter()
    exp_stats = {}
    exp_flat_s2 = defaultdict(list)

    tested_records = []
    null_sim_inputs = []  # Sample up to 50,000 fitted M1 curves across experiments for parametric monotonic-null FDR audit
    rng_null = random.Random(2026)

    replicate_cohorts = defaultdict(dict)
    flagship_curves = {}
    all_qual_meta = []
    seq_s2_down = set()
    seq_s2_any_reg = set()

    LOG2_120 = math.log2(1.20)
    LOG2_125 = math.log2(1.25)
    LOG2_130 = math.log2(1.30)
    LOG2_135 = math.log2(1.35)
    LOG2_150 = math.log2(1.50)

    for rel_path, exp_map in sorted(registry.items()):
        fpath = os.path.join(extracted_root, rel_path)
        if not os.path.exists(fpath):
            raise FileNotFoundError(f"Missing expected curve file: {fpath}")

        with open(fpath, "r", encoding="utf-8", errors="replace") as f:
            header = f.readline().rstrip("\n").split("\t")
            idx = {c: i for i, c in enumerate(header)}
            i_ms = idx["Modified sequence"]
            i_seq = idx.get("Sequence", -1)
            i_exp = idx["Experiment"]
            i_gn = idx.get("Gene names", -1)
            i_psty = idx.get("Phospho (STY)", -1)
            i_mc = idx.get("Missed cleavages", -1)
            i_pep = idx.get("Min PEP", -1)
            i_sc = idx.get("Max Score", -1)
            i_sig = idx.get("Curve signal", -1)
            i_reg = idx.get("Regulation", -1)

            for line in f:
                hygiene_counts["01_raw_rows_total"] += 1
                parts = line.rstrip("\n").split("\t")
                if len(parts) < len(header):
                    parts.extend([""] * (len(header) - len(parts)))

                exp_name = parts[i_exp]
                cfg = exp_map.get(exp_name, exp_map.get("*"))
                if cfg is None:
                    hygiene_counts["02_unmapped_experiment"] += 1
                    continue

                channels, doses_raw, unit, quant, min_sig, is_valid_anchored, excl_reason = cfg
                exp_uid = f"{rel_path}::{exp_name}"
                if exp_uid not in exp_stats:
                    cell, drug, t_str, rep, mech, target = parse_exp_meta(exp_name)
                    exp_stats[exp_uid] = {
                        "archive": os.path.dirname(rel_path),
                        "file": os.path.basename(rel_path),
                        "experiment": exp_name,
                        "cell_line": cell,
                        "drug": drug,
                        "time": t_str,
                        "replicate": rep,
                        "quantification": quant,
                        "dose_unit": unit,
                        "mechanism_class": mech,
                        "primary_target": target,
                        "valid_anchored_dose_series": is_valid_anchored,
                        "exclusion_reason": excl_reason,
                        "raw_rows": 0,
                        "unmodified_dropped": 0,
                        "low_id_or_signal_dropped": 0,
                        "insufficient_doses_dropped": 0,
                        "qual_phosphopeptides_kept": 0,
                        "decryptm_up": 0,
                        "decryptm_down": 0,
                        "decryptm_unregulated": 0,
                        "validated_biphasic_135x": 0,
                        "validated_biphasic_150x": 0,
                        "validated_bell_135x": 0,
                        "validated_ushape_135x": 0,
                        "biphasic_missed_by_decryptm_135x": 0,
                    }
                st = exp_stats[exp_uid]
                st["raw_rows"] += 1

                mod_seq = parts[i_ms]
                n_ph = int(parts[i_psty]) if (i_psty >= 0 and parts[i_psty].isdigit()) else mod_seq.count("(ph)")
                if "(ph)" not in mod_seq or n_ph < 1:
                    hygiene_counts["03_unmodified_carryover_dropped"] += 1
                    st["unmodified_dropped"] += 1
                    continue

                pep_val = float(parts[i_pep]) if (i_pep >= 0 and parts[i_pep] not in ("", "NaN", "nan")) else 1.0
                sc_val = float(parts[i_sc]) if (i_sc >= 0 and parts[i_sc] not in ("", "NaN", "nan")) else 0.0
                if pep_val > 0.01 or sc_val < 40.0:
                    hygiene_counts["04_low_pep_or_score_dropped"] += 1
                    st["low_id_or_signal_dropped"] += 1
                    continue

                if i_sig >= 0 and parts[i_sig] not in ("", "NaN", "nan"):
                    sig_val = float(parts[i_sig])
                    if sig_val < min_sig:
                        hygiene_counts["04b_low_reporter_signal_dropped"] += 1
                        st["low_id_or_signal_dropped"] += 1
                        continue

                if not is_valid_anchored:
                    hygiene_counts["05_non_anchored_design_excluded"] += 1
                    continue

                by_dose = {}
                missing_ch = 0
                for ch, d_val in zip(channels, doses_raw):
                    col_i = idx.get(f"TMT Channel Ratio {ch}", -1)
                    v_str = parts[col_i].strip() if col_i >= 0 else ""
                    if v_str in ("", "NaN", "nan", "NA"):
                        missing_ch += 1
                        continue
                    fv = float(v_str)
                    if fv <= 0.0:
                        missing_ch += 1
                        continue
                    if d_val in by_dose:
                        by_dose[d_val][0] += fv
                        by_dose[d_val][1] += 1
                    else:
                        by_dose[d_val] = [fv, 1]

                hygiene_counts["total_channel_slots_checked"] += len(channels)
                hygiene_counts["missing_or_zero_channel_slots"] += missing_ch

                if 0.0 not in by_dose or len(by_dose) < 8:
                    hygiene_counts["06_fewer_than_8_valid_doses_or_missing_ctrl"] += 1
                    st["insufficient_doses_dropped"] += 1
                    continue

                d_tuple = tuple(sorted(by_dose.keys()))
                y_lin = [by_dose[d][0] / by_dose[d][1] for d in d_tuple]
                y0 = y_lin[0]
                z_vec = [math.log2(y / y0) for y in y_lin]

                hygiene_counts["07_quality_anchored_phosphopeptides_kept"] += 1
                st["qual_phosphopeptides_kept"] += 1

                reg_lbl = parts[i_reg].strip() if i_reg >= 0 else ""
                if reg_lbl == "up":
                    st["decryptm_up"] += 1
                elif reg_lbl == "down":
                    st["decryptm_down"] += 1
                else:
                    st["decryptm_unregulated"] += 1

                gn_str = parts[i_gn].strip() if i_gn >= 0 else ""
                seq_str = parts[i_seq].strip() if i_seq >= 0 else ""
                mc_val = int(parts[i_mc]) if (i_mc >= 0 and parts[i_mc].isdigit()) else 0
                is_multi = n_ph >= 2
                zero_mc = (mc_val == 0)
                hub_flag = is_signaling_hub(gn_str)
                if is_multi and reg_lbl == "down":
                    seq_s2_down.add((exp_uid, seq_str))
                if is_multi and reg_lbl in ("up", "down"):
                    seq_s2_any_reg.add((exp_uid, seq_str))

                qual_idx = len(all_qual_meta)
                # [exp_uid, is_multi, zero_mc, hub_flag, reg_lbl, is_biph_135, is_biph_150, seq_str, n_ph, is_bell, is_stringent_bell]
                all_qual_meta.append([exp_uid, is_multi, zero_mc, hub_flag, reg_lbl, False, False, seq_str, n_ph, False, False])

                # Estimate per-experiment baseline channel measurement noise s0^2 from low-variation peptides
                span = max(z_vec) - min(z_vec)
                if span < LOG2_130 and len(exp_flat_s2[exp_uid]) < 6000:
                    s2_est = sum((z_vec[k + 1] - z_vec[k]) ** 2 for k in range(1, len(z_vec) - 1)) / (2.0 * max(len(z_vec) - 2, 1))
                    exp_flat_s2[exp_uid].append(s2_est)

                # Store replicate cohorts
                if os.path.dirname(rel_path) == "3_EGFR_Inhibitors_Curves":
                    replicate_cohorts[("A431_Quadruplicates_MS3", st["drug"], mod_seq)][st["replicate"]] = (d_tuple, z_vec, reg_lbl, gn_str)
                elif os.path.dirname(rel_path) == "Dasatinib_Triplicates_Curves":
                    replicate_cohorts[("K562_Dasatinib_MS2_vs_MS3", "Dasatinib", mod_seq)][f"{quant}_{st['replicate']}"] = (d_tuple, z_vec, reg_lbl, gn_str)

                _maybe_capture_flagship(flagship_curves, exp_uid, exp_name, gn_str, mod_seq, reg_lbl, d_tuple, z_vec, get_solver)

                # Paired-endpoint anchors + adjacent-interior-dose support screen
                lo_end = 0.5 * (z_vec[0] + z_vec[1])
                hi_end = 0.5 * (z_vec[-2] + z_vec[-1])
                top_ref = max(z_vec[0], lo_end, z_vec[-1], hi_end)
                bot_ref = min(z_vec[0], lo_end, z_vec[-1], hi_end)

                interior = z_vec[1:-1]
                max_int = max(interior)
                min_int = min(interior)
                adj_above = any(interior[k] >= top_ref + LOG2_120 and interior[k + 1] >= top_ref + LOG2_120 for k in range(len(interior) - 1))
                adj_below = any(interior[k] <= bot_ref - LOG2_120 and interior[k + 1] <= bot_ref - LOG2_120 for k in range(len(interior) - 1))

                has_interior_cand = (
                    (adj_above and max_int >= top_ref + LOG2_130)
                    or (adj_below and min_int <= bot_ref - LOG2_130)
                )

                should_fit = (reg_lbl in ("up", "down")) or has_interior_cand or (span >= LOG2_150)

                if should_fit:
                    solver = get_solver(d_tuple)
                    m0 = solver.fit_m0(z_vec)
                    m1 = solver.fit_m1_hill(z_vec, polish_steps=6 if has_interior_cand else 2)
                    m2 = solver.fit_m2_rational(z_vec, polish=has_interior_cand)

                    n_pts = len(d_tuple)
                    aic1, bic1 = compute_aic_bic(m1["rss"], n_pts, 4)
                    aic2, bic2 = compute_aic_bic(m2["rss"], n_pts, 5)
                    daic_1v2 = aic1 - aic2
                    dbic_1v2 = bic1 - bic2

                    df2 = n_pts - 5
                    if m2["rss"] < m1["rss"] and df2 > 0:
                        f_raw = (m1["rss"] - m2["rss"]) / max(m2["rss"] / df2, 1e-12)
                        p_f_raw = f_dist_sf(f_raw, 1, df2)
                    else:
                        f_raw = 0.0
                        p_f_raw = 1.0

                    yh2 = m2["yhat"]
                    yh_top_end = max(yh2[0], 0.5 * (yh2[0] + yh2[1]), yh2[-1], 0.5 * (yh2[-2] + yh2[-1]))
                    yh_bot_end = min(yh2[0], 0.5 * (yh2[0] + yh2[1]), yh2[-1], 0.5 * (yh2[-2] + yh2[-1]))
                    bell_exc_obs = max_int - top_ref
                    ushape_exc_obs = bot_ref - min_int
                    bell_exc_fit = max(yh2[1:-1]) - yh_top_end
                    ushape_exc_fit = yh_bot_end - min(yh2[1:-1])

                    shape_dir = "monotonic_or_ambig"
                    obs_exc = 0.0
                    peak_idx = 0
                    if adj_above and bell_exc_obs >= LOG2_135 and bell_exc_fit >= LOG2_125:
                        shape_dir = "bell"
                        obs_exc = bell_exc_obs
                        peak_idx = 1 + interior.index(max_int)
                    elif adj_below and ushape_exc_obs >= LOG2_135 and ushape_exc_fit >= LOG2_125:
                        shape_dir = "ushape"
                        obs_exc = ushape_exc_obs
                        peak_idx = 1 + interior.index(min_int)

                    tss = max(m0["rss"], 1e-12)
                    tested_records.append({
                        "qual_idx": qual_idx,
                        "exp_uid": exp_uid,
                        "experiment": exp_name,
                        "cell_line": st["cell_line"],
                        "drug": st["drug"],
                        "quant": quant,
                        "unit": unit,
                        "gene": gn_str,
                        "mod_seq": mod_seq,
                        "n_phospho": n_ph,
                        "missed_cleavages": mc_val,
                        "is_hub": hub_flag,
                        "decryptm_reg": reg_lbl,
                        "n_pts": n_pts,
                        "rss_m1": m1["rss"],
                        "rss_m2": m2["rss"],
                        "rmse_m0": math.sqrt(m0["rss"] / n_pts),
                        "rmse_m1": math.sqrt(m1["rss"] / n_pts),
                        "rmse_m2": math.sqrt(m2["rss"] / n_pts),
                        "mae_m1": sum(abs(a - b) for a, b in zip(z_vec, m1["yhat"])) / n_pts,
                        "mae_m2": sum(abs(a - b) for a, b in zip(z_vec, m2["yhat"])) / n_pts,
                        "r2_m1": 1.0 - m1["rss"] / tss,
                        "r2_m2": 1.0 - m2["rss"] / tss,
                        "daic_m1_minus_m2": daic_1v2,
                        "dbic_m1_minus_m2": dbic_1v2,
                        "f_raw": f_raw,
                        "p_f_raw": p_f_raw,
                        "shape_dir": shape_dir,
                        "obs_excursion_log2": obs_exc,
                        "obs_excursion_fold": 2.0 ** obs_exc,
                        "extremum_dose": d_tuple[peak_idx] if peak_idx > 0 else 0.0,
                        "extremum_ratio_vs_ctrl": 2.0 ** z_vec[peak_idx] if peak_idx > 0 else 1.0,
                        "end_ratio_vs_ctrl": 2.0 ** z_vec[-1],
                    })

                    # Subsample monotonic/fitted M1 curves for parametric monotonic-null simulation
                    if len(null_sim_inputs) < 50000 and (len(tested_records) % 4 == 1):
                        null_sim_inputs.append((exp_uid, d_tuple, m1["yhat"]))
                elif len(null_sim_inputs) < 50000 and (qual_idx % 40 == 0):
                    null_sim_inputs.append((exp_uid, d_tuple, [0.0] * len(d_tuple)))

    print(f"      Quality-anchored phosphopeptide curves: {hygiene_counts['07_quality_anchored_phosphopeptides_kept']:,}")
    print(f"      Dose-responsive / candidate curves fitted by M0, M1, M2: {len(tested_records):,}")

    # -----------------------------------------------------------------------
    # Smyth (2004) Empirical-Bayes Moderated F-Test + BH-FDR + Parametric Null Audit
    # -----------------------------------------------------------------------
    print("[3/5] Computing empirical-Bayes moderated F-statistics, BH-FDR & 50k monotonic-null FDR audit...")
    D0_PRIOR = 15.0
    exp_s0_sq = {}
    for e_uid, s2_list in exp_flat_s2.items():
        if s2_list:
            s2_list.sort()
            exp_s0_sq[e_uid] = max(s2_list[len(s2_list) // 2], 1e-5)
        else:
            exp_s0_sq[e_uid] = 0.008

    mod_p_values = []
    for rec in tested_records:
        df2 = rec["n_pts"] - 5
        if rec["rss_m2"] < rec["rss_m1"] and df2 > 0:
            s0_sq = exp_s0_sq.get(rec["exp_uid"], 0.008)
            s2_obs = rec["rss_m2"] / df2
            s2_mod = (D0_PRIOR * s0_sq + df2 * s2_obs) / (D0_PRIOR + df2)
            f_mod = (rec["rss_m1"] - rec["rss_m2"]) / max(s2_mod, 1e-12)
            p_mod = f_dist_sf(f_mod, 1, int(round(D0_PRIOR + df2)))
        else:
            f_mod = 0.0
            p_mod = 1.0
        rec["f_mod"] = f_mod
        rec["p_mod"] = p_mod
        mod_p_values.append(p_mod)

    # Benjamini-Hochberg across ALL fitted records (~230k+ curves!)
    q_mod_values = benjamini_hochberg(mod_p_values)

    validated_biphasic_135 = []
    validated_biphasic_150 = []

    for rec, q_mod in zip(tested_records, q_mod_values):
        rec["q_mod_bh"] = q_mod
        is_val_135 = (
            rec["shape_dir"] in ("bell", "ushape")
            and rec["daic_m1_minus_m2"] >= 6.0
            and rec["r2_m2"] >= 0.70
            and rec["p_f_raw"] < 0.05
            and q_mod < 0.01
        )
        rec["validated_135x"] = is_val_135
        is_val_150 = is_val_135 and (rec["obs_excursion_log2"] >= LOG2_150)
        rec["validated_150x"] = is_val_150

        if is_val_135:
            validated_biphasic_135.append(rec)
            all_qual_meta[rec["qual_idx"]][5] = True
            st = exp_stats[rec["exp_uid"]]
            st["validated_biphasic_135x"] += 1
            if rec["shape_dir"] == "bell":
                st["validated_bell_135x"] += 1
                all_qual_meta[rec["qual_idx"]][9] = True
                if is_val_150 and rec["daic_m1_minus_m2"] >= 10.0:
                    all_qual_meta[rec["qual_idx"]][10] = True
            else:
                st["validated_ushape_135x"] += 1
            if rec["decryptm_reg"] == "":
                st["biphasic_missed_by_decryptm_135x"] += 1
            if is_val_150:
                validated_biphasic_150.append(rec)
                all_qual_meta[rec["qual_idx"]][6] = True
                st["validated_biphasic_150x"] += 1

    # Parametric Monotonic-Null Simulation Audit (M1 + Gaussian noise N(0, s0_e))
    # Uses the exact maximum p_mod cutoff achieved by q_mod < 0.01 in real data
    max_passing_pmod = max((r["p_mod"] for r in validated_biphasic_135), default=1e-4)
    null_false_positives = 0
    for e_uid, d_tup, yhat_m1 in null_sim_inputs:
        s0_sq = exp_s0_sq.get(e_uid, 0.008)
        sd0 = math.sqrt(s0_sq)
        zn_raw = [y + rng_null.gauss(0.0, sd0) for y in yhat_m1]
        zn = [v - zn_raw[0] for v in zn_raw]
        lo_e = 0.5 * (zn[0] + zn[1])
        hi_e = 0.5 * (zn[-2] + zn[-1])
        top_r = max(zn[0], lo_e, zn[-1], hi_e)
        bot_r = min(zn[0], lo_e, zn[-1], hi_e)
        inter = zn[1:-1]
        adj_a = any(inter[k] >= top_r + LOG2_120 and inter[k + 1] >= top_r + LOG2_120 for k in range(len(inter) - 1))
        adj_b = any(inter[k] <= bot_r - LOG2_120 and inter[k + 1] <= bot_r - LOG2_120 for k in range(len(inter) - 1))
        mx_i, mn_i = max(inter), min(inter)
        if not ((adj_a and mx_i >= top_r + LOG2_135) or (adj_b and mn_i <= bot_r - LOG2_135)):
            continue
        slv = get_solver(d_tup)
        m0n = slv.fit_m0(zn)
        m1n = slv.fit_m1_hill(zn, polish_steps=6)
        m2n = slv.fit_m2_rational(zn, polish=True)
        if m2n["rss"] >= m1n["rss"]:
            continue
        n_p = len(zn)
        a1n, _ = compute_aic_bic(m1n["rss"], n_p, 4)
        a2n, _ = compute_aic_bic(m2n["rss"], n_p, 5)
        r2n = 1.0 - m2n["rss"] / max(m0n["rss"], 1e-12)
        if (a1n - a2n) < 6.0 or r2n < 0.70:
            continue
        yhn = m2n["yhat"]
        yht = max(yhn[0], 0.5 * (yhn[0] + yhn[1]), yhn[-1], 0.5 * (yhn[-2] + yhn[-1]))
        yhb = min(yhn[0], 0.5 * (yhn[0] + yhn[1]), yhn[-1], 0.5 * (yhn[-2] + yhn[-1]))
        ok_shape = (adj_a and mx_i >= top_r + LOG2_135 and max(yhn[1:-1]) - yht >= LOG2_125) or (
            adj_b and mn_i <= bot_r - LOG2_135 and yhb - min(yhn[1:-1]) >= LOG2_125
        )
        if not ok_shape:
            continue
        df2n = n_p - 5
        f_rn = (m1n["rss"] - m2n["rss"]) / max(m2n["rss"] / df2n, 1e-12)
        p_rn = f_dist_sf(f_rn, 1, df2n)
        s2_mn = (D0_PRIOR * s0_sq + df2n * (m2n["rss"] / df2n)) / (D0_PRIOR + df2n)
        p_mn = f_dist_sf((m1n["rss"] - m2n["rss"]) / max(s2_mn, 1e-12), 1, int(round(D0_PRIOR + df2n)))
        if p_rn < 0.05 and p_mn <= max_passing_pmod:
            null_false_positives += 1

    validated_biphasic_135.sort(key=lambda r: r["daic_m1_minus_m2"], reverse=True)
    tsv_path = os.path.join(OUT_DIR, "validated_biphasic_curves.tsv")
    with open(tsv_path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "experiment", "cell_line", "drug", "quant", "gene", "mod_seq", "n_phospho",
            "missed_cleavages", "is_hub", "shape_dir", "decryptm_reg",
            "extremum_dose", "unit", "extremum_ratio_vs_ctrl", "end_ratio_vs_ctrl",
            "obs_excursion_fold", "rmse_m1", "rmse_m2", "r2_m1", "r2_m2",
            "daic_m1_minus_m2", "dbic_m1_minus_m2", "f_raw", "p_f_raw", "f_mod", "q_mod_bh"
        ])
        for r in validated_biphasic_135:
            w.writerow([
                r["experiment"], r["cell_line"], r["drug"], r["quant"], r["gene"], r["mod_seq"],
                r["n_phospho"], r["missed_cleavages"], int(r["is_hub"]), r["shape_dir"], r["decryptm_reg"],
                r["extremum_dose"], r["unit"], round(r["extremum_ratio_vs_ctrl"], 4), round(r["end_ratio_vs_ctrl"], 4),
                round(r["obs_excursion_fold"], 4), round(r["rmse_m1"], 4), round(r["rmse_m2"], 4),
                round(r["r2_m1"], 4), round(r["r2_m2"], 4), round(r["daic_m1_minus_m2"], 2),
                round(r["dbic_m1_minus_m2"], 2), round(r["f_raw"], 2), f"{r['p_f_raw']:.3e}",
                round(r["f_mod"], 2), f"{r['q_mod_bh']:.3e}"
            ])

    print("[4/5] Evaluating Train/Validation/Test cross-replicate generalization & MS2->MS3 transfer...")
    oos_results = evaluate_out_of_sample_generalization(replicate_cohorts, get_solver)

    print("[5/5] Testing Theorem 3A (multisite intermediates) & Theorem 3B (signaling hubs) enrichments...")
    enrichment_results = compute_structural_enrichments(all_qual_meta, seq_s2_down, seq_s2_any_reg)

    biph_rmse_m0 = bootstrap_ci_mean([r["rmse_m0"] for r in validated_biphasic_135], n_boot=1000)
    biph_rmse_m1 = bootstrap_ci_mean([r["rmse_m1"] for r in validated_biphasic_135], n_boot=1000)
    biph_rmse_m2 = bootstrap_ci_mean([r["rmse_m2"] for r in validated_biphasic_135], n_boot=1000)
    biph_mae_m1 = bootstrap_ci_mean([r["mae_m1"] for r in validated_biphasic_135], n_boot=1000)
    biph_mae_m2 = bootstrap_ci_mean([r["mae_m2"] for r in validated_biphasic_135], n_boot=1000)
    biph_r2_m1 = bootstrap_ci_mean([r["r2_m1"] for r in validated_biphasic_135], n_boot=1000)
    biph_r2_m2 = bootstrap_ci_mean([r["r2_m2"] for r in validated_biphasic_135], n_boot=1000)

    missed_135 = sum(1 for r in validated_biphasic_135 if r["decryptm_reg"] == "")
    missed_150 = sum(1 for r in validated_biphasic_150 if r["decryptm_reg"] == "")
    n_bell_135 = sum(1 for r in validated_biphasic_135 if r["shape_dir"] == "bell")
    n_ushape_135 = sum(1 for r in validated_biphasic_135 if r["shape_dir"] == "ushape")

    ms3_qual = sum(s["qual_phosphopeptides_kept"] for s in exp_stats.values() if s["valid_anchored_dose_series"] and s["quantification"] == "ms3")
    ms3_biph = sum(s["validated_biphasic_135x"] for s in exp_stats.values() if s["valid_anchored_dose_series"] and s["quantification"] == "ms3")
    ms2_qual = sum(s["qual_phosphopeptides_kept"] for s in exp_stats.values() if s["valid_anchored_dose_series"] and s["quantification"] == "ms2")
    ms2_biph = sum(s["validated_biphasic_135x"] for s in exp_stats.values() if s["valid_anchored_dose_series"] and s["quantification"] == "ms2")

    est_null_fp_full = null_false_positives * (hygiene_counts["07_quality_anchored_phosphopeptides_kept"] / max(len(null_sim_inputs), 1))
    emp_null_fdr = min(1.0, est_null_fp_full / max(len(validated_biphasic_135), 1))

    summary = {
        "elapsed_seconds": round(time.time() - t_start, 2),
        "decryptm_hygiene": dict(hygiene_counts),
        "n_experiments_total": len(exp_stats),
        "n_experiments_valid_anchored": sum(1 for s in exp_stats.values() if s["valid_anchored_dose_series"]),
        "parametric_monotonic_null_audit": {
            "n_simulated_monotonic_curves": len(null_sim_inputs),
            "false_positives_passing_all_gates": null_false_positives,
            "false_positive_rate_per_curve": round(null_false_positives / max(len(null_sim_inputs), 1), 6),
            "estimated_empirical_fdr": round(emp_null_fdr, 5),
        },
        "biphasic_discovery_summary": {
            "total_quality_phosphopeptide_curves": hygiene_counts["07_quality_anchored_phosphopeptides_kept"],
            "total_curves_fitted_m0_m1_m2": len(tested_records),
            "total_decryptm_monotonic_regulated": sum(s["decryptm_up"] + s["decryptm_down"] for s in exp_stats.values() if s["valid_anchored_dose_series"]),
            "validated_biphasic_135x_total": len(validated_biphasic_135),
            "validated_bell_135x": n_bell_135,
            "validated_ushape_135x": n_ushape_135,
            "biphasic_135x_missed_by_decryptm": missed_135,
            "biphasic_135x_missed_fraction": round(missed_135 / max(len(validated_biphasic_135), 1), 4),
            "validated_biphasic_150x_stringent": len(validated_biphasic_150),
            "biphasic_150x_missed_by_decryptm": missed_150,
            "biphasic_150x_missed_fraction": round(missed_150 / max(len(validated_biphasic_150), 1), 4),
            "ms3_subset": {
                "qual_curves": ms3_qual,
                "validated_biphasic_135x": ms3_biph,
                "rate_pct": round(100.0 * ms3_biph / max(ms3_qual, 1), 3),
            },
            "ms2_subset": {
                "qual_curves": ms2_qual,
                "validated_biphasic_135x": ms2_biph,
                "rate_pct": round(100.0 * ms2_biph / max(ms2_qual, 1), 3),
            },
            "model_metrics_on_validated_biphasic_ci95": {
                "rmse_m0_null": [round(x, 4) for x in biph_rmse_m0],
                "rmse_m1_hill": [round(x, 4) for x in biph_rmse_m1],
                "rmse_m2_rational": [round(x, 4) for x in biph_rmse_m2],
                "mae_m1_hill": [round(x, 4) for x in biph_mae_m1],
                "mae_m2_rational": [round(x, 4) for x in biph_mae_m2],
                "r2_m1_hill": [round(x, 4) for x in biph_r2_m1],
                "r2_m2_rational": [round(x, 4) for x in biph_r2_m2],
            },
        },
        "pxd021836_akt_modality_validation": pxd021836_summary,
        "out_of_sample_generalization": oos_results,
        "structural_enrichments_theorems_3a_3b": enrichment_results,
        "per_experiment_breakdown": list(exp_stats.values()),
        "top_30_biphasic_examples": [
            {k: v for k, v in r.items() if k not in ("qual_idx", "rss_m1", "rss_m2")}
            for r in validated_biphasic_135[:30]
        ],
    }

    with open(os.path.join(OUT_DIR, "step2a_summary_metrics.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    with open(os.path.join(OUT_DIR, "flagship_case_studies.json"), "w", encoding="utf-8") as f:
        json.dump(flagship_curves, f, indent=2)

    print("\n=== STEP 2A COMPLETE ===")
    print(f"Elapsed: {summary['elapsed_seconds']}s")
    print(f"Cohorts: {summary['n_experiments_total']} total ({summary['n_experiments_valid_anchored']} valid anchored)")
    print(f"Validated biphasic curves (>=1.35x, >=2 adj interior pts, dAIC>=6, R2>=0.70, p_raw<0.05, q_mod<0.01): {len(validated_biphasic_135):,}")
    print(f"  - Bell-shaped (paradoxical low-dose surge -> high-dose inhibit): {n_bell_135:,}")
    print(f"  - U-shaped (low-dose inhibit -> high-dose rebound): {n_ushape_135:,}")
    print(f"  - Missed as 'unregulated' by decryptM: {missed_135:,} / {len(validated_biphasic_135):,} ({100.0*missed_135/max(len(validated_biphasic_135),1):.1f}%)")
    print(f"  - Stringent >=1.50x tier: {len(validated_biphasic_150):,} ({missed_150:,} missed by decryptM = {100.0*missed_150/max(len(validated_biphasic_150),1):.1f}%)")
    print(f"  - 50k Parametric Monotonic-Null False Positives: {null_false_positives} / {len(null_sim_inputs):,} (est. empirical FDR = {100.0*emp_null_fdr:.2f}%)")
    print(f"  - Validated biphasic M1 Hill R2 = {biph_r2_m1[0]:.3f} -> M2 Rational R2 = {biph_r2_m2[0]:.3f}")
    print("Enrichments:")
    for k, v in enrichment_results.items():
        print(f"  - {k}: OR = {v['odds_ratio']:.3f} (95% CI {v['ci95'][0]:.3f}-{v['ci95'][1]:.3f}), p = {v['p_value']:.3e}")


def _maybe_capture_flagship(store, exp_uid, exp_name, gn_str, mod_seq, reg_lbl, d_tuple, z_vec, get_solver):
    interesting = False
    if exp_name == "ddPTM_K562_Imatinib_30min_R1" and any(g in gn_str for g in ("MAP2K1", "MAP2K2", "MAPK1", "MAPK3", "ABL1", "STAT5", "PTPN11")):
        interesting = True
    elif "A431_Dasatinib_30min" in exp_name and any(g in gn_str for g in ("MAPK1", "MAPK3", "EGFR", "SRC")):
        interesting = True
    elif any(k in exp_name for k in ("MK2206", "AZD8055", "Selumetinib_30min")) and any(g in gn_str for g in ("AKT2", "AKT1S1", "GSK3B", "MAPK1", "MAPK3")):
        interesting = True
    elif exp_name == "ddPTM_BT-474_Lapatinib_2h_R1" and "ERBB2" in gn_str and (("GT" in mod_seq and "GLDVPV" in mod_seq) or "SGGGDLTLGLEPS" in mod_seq):
        interesting = True

    if not interesting:
        return

    solver = get_solver(d_tuple)
    m1 = solver.fit_m1_hill(z_vec, polish_steps=8)
    m2 = solver.fit_m2_rational(z_vec, polish=True)
    n_pts = len(d_tuple)
    aic1, _ = compute_aic_bic(m1["rss"], n_pts, 4)
    aic2, _ = compute_aic_bic(m2["rss"], n_pts, 5)
    tss = max(solver.fit_m0(z_vec)["rss"], 1e-12)

    key = f"{exp_uid}::{gn_str}::{mod_seq}"
    store[key] = {
        "exp_uid": exp_uid,
        "experiment": exp_name,
        "gene": gn_str,
        "mod_seq": mod_seq,
        "decryptm_reg": reg_lbl,
        "doses": list(d_tuple),
        "obs_linear": [round(2.0 ** z, 4) for z in z_vec],
        "obs_log2": [round(z, 4) for z in z_vec],
        "m1_params": [round(x, 4) for x in m1["params"]],
        "m2_params": [round(x, 4) for x in m2["params"]],
        "r2_m1": round(1.0 - m1["rss"] / tss, 4),
        "r2_m2": round(1.0 - m2["rss"] / tss, 4),
        "daic_m1_minus_m2": round(aic1 - a2 if (a2 := aic2) is not None else 0.0, 2),
    }


def evaluate_out_of_sample_generalization(replicate_cohorts, get_solver):
    LOG2_130 = math.log2(1.30)
    LOG2_120 = math.log2(1.20)
    LOG2_118 = math.log2(1.18)

    def summarize_oos_subset(items):
        if not items:
            return {}
        rmse0, rmse1, rmse2, mae1, mae2, diff_rmse = [], [], [], [], [], []
        wins = 0
        for it in items:
            zt = it["z_test"]
            n = len(zt)
            r0 = math.sqrt(sum((a - b) ** 2 for a, b in zip(zt, it["yhat_m0"])) / n)
            r1 = math.sqrt(sum((a - b) ** 2 for a, b in zip(zt, it["yhat_m1"])) / n)
            r2 = math.sqrt(sum((a - b) ** 2 for a, b in zip(zt, it["yhat_m2"])) / n)
            m1_e = sum(abs(a - b) for a, b in zip(zt, it["yhat_m1"])) / n
            m2_e = sum(abs(a - b) for a, b in zip(zt, it["yhat_m2"])) / n
            rmse0.append(r0)
            rmse1.append(r1)
            rmse2.append(r2)
            mae1.append(m1_e)
            mae2.append(m2_e)
            diff_rmse.append(r1 - r2)
            if r2 < r1:
                wins += 1
        t_st, p_v = one_sample_t_test(diff_rmse, 0.0)
        return {
            "n_peptides": len(items),
            "test_rmse_m0_ci95": [round(x, 4) for x in bootstrap_ci_mean(rmse0, 2000)],
            "test_rmse_m1_hill_ci95": [round(x, 4) for x in bootstrap_ci_mean(rmse1, 2000)],
            "test_rmse_m2_rational_ci95": [round(x, 4) for x in bootstrap_ci_mean(rmse2, 2000)],
            "test_mae_m1_hill_ci95": [round(x, 4) for x in bootstrap_ci_mean(mae1, 2000)],
            "test_mae_m2_rational_ci95": [round(x, 4) for x in bootstrap_ci_mean(mae2, 2000)],
            "mean_rmse_reduction_ci95": [round(x, 4) for x in bootstrap_ci_mean(diff_rmse, 2000)],
            "m2_outperforms_m1_win_rate": round(wins / len(items), 4),
            "paired_t_stat": round(t_st, 3),
            "paired_p_value": p_v,
        }

    # 1. K562 Dasatinib MS3 Biological Triplicates: Train R1 -> Validation R2 -> Held-Out Test R3
    #    AND MS2 (Train) -> MS3 (Held-Out Test) Cross-Platform Generalization
    ms2_ms3_table = [0, 0, 0, 0]
    ms2_to_ms3_items = []
    k562_ms3_r1_r2_r3_items = []

    for (cohort, drug, mod_seq), rep_dict in replicate_cohorts.items():
        if cohort != "K562_Dasatinib_MS2_vs_MS3":
            continue

        # A) Pure MS3 Biological Triplicates: Train R1 -> Val R2 -> Unseen Test R3
        if all(k in rep_dict for k in ("ms3_R1", "ms3_R2", "ms3_R3")):
            d1, z1_raw, _, _ = rep_dict["ms3_R1"]
            d2, z2_raw, _, _ = rep_dict["ms3_R2"]
            d3, z3_raw, _, _ = rep_dict["ms3_R3"]
            if d1 == d2 == d3:
                z1 = [v - 0.5 * (z1_raw[0] + z1_raw[1]) for v in z1_raw]
                z2 = [v - 0.5 * (z2_raw[0] + z2_raw[1]) for v in z2_raw]
                z3 = [v - 0.5 * (z3_raw[0] + z3_raw[1]) for v in z3_raw]
                lo_e, hi_e = 0.5 * (z1[0] + z1[1]), 0.5 * (z1[-2] + z1[-1])
                top_r = max(z1[0], lo_e, z1[-1], hi_e)
                bot_r = min(z1[0], lo_e, z1[-1], hi_e)
                inter = z1[1:-1]
                adj_hi = any(inter[i] >= top_r + LOG2_118 and inter[i + 1] >= top_r + LOG2_118 for i in range(len(inter) - 1))
                adj_lo = any(inter[i] <= bot_r - LOG2_118 and inter[i + 1] <= bot_r - LOG2_118 for i in range(len(inter) - 1))
                if (adj_hi and max(inter) >= top_r + LOG2_130) or (adj_lo and min(inter) <= bot_r - LOG2_130):
                    slv = get_solver(d1)
                    m0 = slv.fit_m0(z1)
                    m1 = slv.fit_m1_hill(z1, polish_steps=6)
                    m2 = slv.fit_m2_rational(z1, polish=True)
                    a1, _ = compute_aic_bic(m1["rss"], len(z1), 4)
                    a2, _ = compute_aic_bic(m2["rss"], len(z1), 5)
                    if (a1 - a2) >= 6.0 and (1.0 - m2["rss"] / max(m0["rss"], 1e-12)) >= 0.70:
                        yh1 = predict_m1(m1["params"], d1)
                        yh2 = predict_m2(m2["params"], d1)
                        # Validation gate on R2 ONLY
                        if sum((a - b) ** 2 for a, b in zip(z2, yh2)) < sum((a - b) ** 2 for a, b in zip(z2, yh1)):
                            k562_ms3_r1_r2_r3_items.append({
                                "z_test": z3,
                                "yhat_m0": m0["yhat"],
                                "yhat_m1": yh1,
                                "yhat_m2": yh2,
                            })

        # B) Cross-Quantification Transfer: Train MS2 -> Test MS3
        ms2_keys = [k for k in ("ms2_R1", "ms2_R2", "ms2_R3") if k in rep_dict]
        ms3_keys = [k for k in ("ms3_R1", "ms3_R2", "ms3_R3") if k in rep_dict]
        if len(ms2_keys) >= 2 and len(ms3_keys) >= 2:
            d_ref = rep_dict[ms2_keys[0]][0]
            if all(rep_dict[k][0] == d_ref for k in ms2_keys + ms3_keys):
                z_ms2 = [sum(rep_dict[k][1][i] for k in ms2_keys) / len(ms2_keys) for i in range(len(d_ref))]
                z_ms3 = [sum(rep_dict[k][1][i] for k in ms3_keys) / len(ms3_keys) for i in range(len(d_ref))]

                def is_biph_ms(zv):
                    lo_m = 0.5 * (zv[0] + zv[1])
                    hi_m = 0.5 * (zv[-2] + zv[-1])
                    tr = max(zv[0], lo_m, zv[-1], hi_m)
                    br = min(zv[0], lo_m, zv[-1], hi_m)
                    iv = zv[1:-1]
                    return (
                        (max(iv) >= tr + LOG2_120 and any(iv[i] >= tr + math.log2(1.12) and iv[i + 1] >= tr + math.log2(1.12) for i in range(len(iv) - 1)))
                        or (min(iv) <= br - LOG2_120 and any(iv[i] <= br - math.log2(1.12) and iv[i + 1] <= br - math.log2(1.12) for i in range(len(iv) - 1)))
                    )

                b2 = is_biph_ms(z_ms2)
                b3 = is_biph_ms(z_ms3)
                if b2 and b3:
                    ms2_ms3_table[0] += 1
                elif b2 and not b3:
                    ms2_ms3_table[1] += 1
                elif not b2 and b3:
                    ms2_ms3_table[2] += 1
                else:
                    ms2_ms3_table[3] += 1

                if b2:
                    slv = get_solver(d_ref)
                    m0_tr = slv.fit_m0(z_ms2)
                    m1_tr = slv.fit_m1_hill(z_ms2, polish_steps=6)
                    m2_tr = slv.fit_m2_rational(z_ms2, polish=True)
                    a1, _ = compute_aic_bic(m1_tr["rss"], len(d_ref), 4)
                    a2, _ = compute_aic_bic(m2_tr["rss"], len(d_ref), 5)
                    if (a1 - a2) >= 6.0 and (1.0 - m2_tr["rss"] / max(m0_tr["rss"], 1e-12)) >= 0.70:
                        ms2_to_ms3_items.append({
                            "z_test": z_ms3,
                            "yhat_m0": m0_tr["yhat"],
                            "yhat_m1": predict_m1(m1_tr["params"], d_ref),
                            "yhat_m2": predict_m2(m2_tr["params"], d_ref),
                        })

    or_ms, p_ms, ci_ms = fisher_exact_two_sided(*ms2_ms3_table)

    # 2. A431 Quadruplicates (Dasatinib, Gefitinib, Afatinib, MS3): Recurrence & R4 Test
    recurrence_table = [0, 0, 0, 0]
    a431_r4_items = []
    for (cohort, drug, mod_seq), rep_dict in replicate_cohorts.items():
        if cohort != "A431_Quadruplicates_MS3":
            continue
        if not all(r in rep_dict for r in ("R1", "R2", "R3", "R4")):
            continue
        d1, z1, _, _ = rep_dict["R1"]
        d2, z2, _, _ = rep_dict["R2"]
        d3, z3, _, _ = rep_dict["R3"]
        d4, z4, _, _ = rep_dict["R4"]
        if not (d1 == d2 == d3 == d4):
            continue
        z_12 = [0.5 * (a + b) for a, b in zip(z1, z2)]
        z_34 = [0.5 * (a + b) for a, b in zip(z3, z4)]

        def is_rep_biph(zv):
            lo_m = 0.5 * (zv[0] + zv[1])
            hi_m = 0.5 * (zv[-2] + zv[-1])
            tr = max(zv[0], lo_m, zv[-1], hi_m)
            br = min(zv[0], lo_m, zv[-1], hi_m)
            iv = zv[1:-1]
            return (
                (max(iv) >= tr + LOG2_120 and any(iv[i] >= tr + math.log2(1.14) and iv[i + 1] >= tr + math.log2(1.14) for i in range(len(iv) - 1)))
                or (min(iv) <= br - LOG2_120 and any(iv[i] <= br - math.log2(1.14) and iv[i + 1] <= br - math.log2(1.14) for i in range(len(iv) - 1)))
            )

        b12 = is_rep_biph(z_12)
        b34 = is_rep_biph(z_34)
        if b12 and b34:
            recurrence_table[0] += 1
        elif b12 and not b34:
            recurrence_table[1] += 1
        elif not b12 and b34:
            recurrence_table[2] += 1
        else:
            recurrence_table[3] += 1

        if b12:
            # Demean curve shapes to evaluate shape generalization independent of single-channel ch1 offset
            m_12 = sum(z_12) / len(z_12)
            z_tr_c = [v - m_12 for v in z_12]
            z3_c = [v - sum(z3) / len(z3) for v in z3]
            z4_c = [v - sum(z4) / len(z4) for v in z4]
            slv = get_solver(d1)
            m0 = slv.fit_m0(z_tr_c)
            m1 = slv.fit_m1_hill(z_tr_c, polish_steps=6)
            m2 = slv.fit_m2_rational(z_tr_c, polish=True)
            a1, _ = compute_aic_bic(m1["rss"], len(d1), 4)
            a2, _ = compute_aic_bic(m2["rss"], len(d1), 5)
            if (a1 - a2) >= 6.0 and (1.0 - m2["rss"] / max(m0["rss"], 1e-12)) >= 0.70:
                yh1 = predict_m1(m1["params"], d1)
                yh2 = predict_m2(m2["params"], d1)
                if sum((a - b) ** 2 for a, b in zip(z3_c, yh2)) < sum((a - b) ** 2 for a, b in zip(z3_c, yh1)):
                    a431_r4_items.append({
                        "z_test": z4_c,
                        "yhat_m0": m0["yhat"],
                        "yhat_m1": yh1,
                        "yhat_m2": yh2,
                    })

    or_rec, p_rec, ci_rec = fisher_exact_two_sided(*recurrence_table)

    return {
        "k562_ms3_triplicates_train_r1_val_r2_test_r3": summarize_oos_subset(k562_ms3_r1_r2_r3_items),
        "k562_dasatinib_ms2_vs_ms3_concordance": {
            "contingency_both_ms2only_ms3only_neither": ms2_ms3_table,
            "odds_ratio": round(or_ms, 3),
            "ci95": [round(ci_ms[0], 3), round(ci_ms[1], 3)],
            "fisher_p_value": p_ms,
            "train_ms2_predict_ms3_test": summarize_oos_subset(ms2_to_ms3_items),
        },
        "a431_quadruplicate_recurrence": {
            "contingency_both_r12only_r34only_neither": recurrence_table,
            "odds_ratio": round(or_rec, 3),
            "ci95": [round(ci_rec[0], 3), round(ci_rec[1], 3)],
            "fisher_p_value": p_rec,
            "train_r1r2_val_r3_test_r4_shape": summarize_oos_subset(a431_r4_items),
        },
    }


def compute_structural_enrichments(all_qual_meta, seq_s2_down=None, seq_s2_any_reg=None):
    results = {}
    seq_s2_down = seq_s2_down or set()
    seq_s2_any_reg = seq_s2_any_reg or set()

    def run_test(name, filter_fn, outcome_fn, feature_fn):
        a = b = c = d = 0
        for row in all_qual_meta:
            if not filter_fn(row):
                continue
            is_pos = outcome_fn(row)
            has_feat = feature_fn(row)
            if is_pos and has_feat:
                a += 1
            elif is_pos and not has_feat:
                b += 1
            elif (not is_pos) and has_feat:
                c += 1
            else:
                d += 1
        or_v, p_v, ci = fisher_exact_two_sided(a, b, c, d)
        results[name] = {
            "table_2x2_biphFeat_biphNo_otherFeat_otherNo": [a, b, c, d],
            "rate_in_feature_pct": round(100.0 * a / max(a + c, 1), 4),
            "rate_in_background_pct": round(100.0 * b / max(b + d, 1), 4),
            "odds_ratio": round(or_v, 4),
            "ci95": [round(ci[0], 4), round(ci[1], 4)],
            "p_value": p_v,
        }

    run_test("Theorem3A_Multisite_vs_AllPhospho", lambda r: True, lambda r: r[5], lambda r: r[1])
    run_test("Theorem3A_Multisite_ZeroMissedCleavage_Only", lambda r: r[2], lambda r: r[5], lambda r: r[1])
    run_test("Theorem3A_Multisite_Biphasic_vs_MonotonicRegulated", lambda r: r[5] or (r[4] in ("up", "down")), lambda r: r[5], lambda r: r[1])
    run_test("Theorem3B_SignalingHubs_vs_AllPhospho", lambda r: True, lambda r: r[5], lambda r: r[3])
    run_test("Theorem3B_SignalingHubs_Biphasic_vs_MonotonicRegulated", lambda r: r[5] or (r[4] in ("up", "down")), lambda r: r[5], lambda r: r[3])
    run_test("Theorem3A_S1_Bell_Given_Sibling_S2_Down", lambda r: r[8] == 1, lambda r: r[9], lambda r: (r[0], r[7]) in seq_s2_down)
    run_test("Theorem3A_S1_Bell_Given_Sibling_S2_Down_ZeroMissedCleavage", lambda r: r[8] == 1 and r[2], lambda r: r[9], lambda r: (r[0], r[7]) in seq_s2_down)
    run_test("Theorem3A_S1_Biphasic_Given_Sibling_S2_Regulated", lambda r: r[8] == 1, lambda r: r[5], lambda r: (r[0], r[7]) in seq_s2_any_reg)
    run_test("Theorem3B_SignalingHubs_BellSurge_vs_AllPhospho", lambda r: True, lambda r: r[9], lambda r: r[3])
    run_test("Theorem3B_SignalingHubs_StringentBell_vs_AllPhospho", lambda r: True, lambda r: r[10], lambda r: r[3])
    return results


if __name__ == "__main__":
    main()
