#!/usr/bin/env python3
"""
Generates Publication-Grade Vector Figure 4 (Figure4_PanCancer_DepMap_Validation.svg)
100% dynamically from Step 2C empirical outputs:
  - analysis/step2c_depmap/results/step2c_summary_metrics.json
  - analysis/step2c_depmap/results/pankinome_285drug_crispr_concordance.tsv
"""

import csv
import json
import math
import os
import shutil
import xml.etree.ElementTree as ET

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(SCRIPT_DIR, "results")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def esc(s) -> str:
    return (
        str(s)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def fmt_p(p: float) -> str:
    if p < 1e-99:
        return "&lt;1e-99"
    if p < 1e-3:
        return f"{p:.1e}"
    return f"{p:.3f}"


def main():
    with open(os.path.join(RES_DIR, "step2c_summary_metrics.json"), "r", encoding="utf-8") as f:
        m = json.load(f)

    kinome_rows = []
    with open(os.path.join(RES_DIR, "pankinome_285drug_crispr_concordance.tsv"), "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["spearman_r_best_target"] = float(row["spearman_r_best_target"])
            row["n_lines"] = int(row["n_lines"])
            kinome_rows.append(row)

    W, H = 1440, 1080
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
        f'font-family="Helvetica Neue, Arial, sans-serif">'
    )
    svg.append(
        """
    <defs>
      <style>
        .title { font-size: 18.5px; font-weight: 700; fill: #0f172a; }
        .subtitle { font-size: 11.4px; fill: #475569; }
        .ptitle { font-size: 12.8px; font-weight: 700; fill: #0f172a; }
        .psub { font-size: 10.2px; fill: #475569; }
        .sec { font-size: 10.6px; font-weight: 700; fill: #1e293b; }
        .axlbl { font-size: 9.9px; font-weight: 600; fill: #334155; }
        .tick { font-size: 9.0px; fill: #475569; }
        .leg { font-size: 9.4px; fill: #1e293b; }
        .badge { font-size: 9.2px; font-weight: 700; }
        .small { font-size: 8.8px; fill: #475569; }
        .gene { font-size: 9.2px; font-weight: 600; fill: #0f172a; }
      </style>
    </defs>
    """
    )

    meta = m["metadata"]
    p1 = m["pillar1_akt_pancancer_modality_screen"]
    p2 = m["pillar2_pankinome_drug_crispr_atlas"]
    p3 = m["pillar3_modality_class_contrasts"]

    # Master Canvas & Header
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="22" y="30" class="title">'
        'Figure 4 | Pan-Cancer Degrader Cytotoxicity, Dual-MS Stoichiometric Predictors &amp; Kinome-Wide Modality Non-Equivalence'
        '</text>'
    )
    svg.append(
        f'<text x="22" y="48" class="subtitle">'
        f'Validation of Theorems 1-4 across {meta["total_raw_az_wells"]:,} raw AKT GI wells ({meta["n_complete_3drug_az_lines"]} lines), '
        f'CCLE RPPA + Sanger ProCan DIA-MS + Broad CCLE TMT-MS, and {p2["n_pure_kinase_inhibitors"]} pure kinase inhibitors x DepMap 24Q2 CRISPR'
        f'</text>'
    )

    panels = [
        (20, 62, 690, 480),   # Panel A
        (726, 62, 694, 480),  # Panel B
        (20, 558, 690, 502),  # Panel C
        (726, 558, 694, 502), # Panel D
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" '
            f'fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>'
        )

    # =========================================================================
    # PANEL A: Head-to-Head Pan-Cancer AKT Degraders vs Ipatasertib (302 Lines)
    # =========================================================================
    px, py, pw, ph = panels[0]
    rw = p1["raw_well_302_panel"]
    n302 = rw["n_cell_lines"]
    svg.append(
        f'<text x="{px+16}" y="{py+23}" class="ptitle">'
        f'A. Pan-Cancer AKT Degraders Convert Catalytic Cytostasis into On-Target Net Cell Death (N = {n302})</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+40}" class="psub">'
        f'OSF us45v Day-0-normalized 144 h curves ({meta["total_raw_az_wells"]:,} wells); selective &lt;=3.33 uM window excludes 10 uM tox spike</text>'
    )

    # Subpanel A1 (Left): 9-dose GI trajectories + Excluded 10 uM Toxicity Zone
    svg.append(f'<text x="{px+16}" y="{py+63}" class="sec">Mean Day-0 Growth Inhibition Trajectory (9 Doses)</text>')
    ax0, ax1 = px + 54, px + 356
    ay0, ay1 = py + 76, py + 368

    def x_dose(k_idx):
        return ax0 + (k_idx / 8.0) * (ax1 - ax0)

    def y_gi(val):
        # val in [-0.1, 1.85] -> ay1..ay0
        return ay1 - ((val - (-0.1)) / 1.95) * (ay1 - ay0)

    # Shaded selective window (Doses 0..7: 1.52 nM to 3.33 uM) vs Excluded 10 uM Tox Zone (7..8)
    x_d7 = x_dose(7)
    svg.append(f'<rect x="{ax0}" y="{ay0}" width="{x_d7 - ax0:.1f}" height="{ay1 - ay0}" fill="#f0fdf4" opacity="0.7"/>')
    svg.append(f'<rect x="{x_d7:.1f}" y="{ay0}" width="{ax1 - x_d7:.1f}" height="{ay1 - ay0}" fill="#fef2f2" opacity="0.85"/>')
    svg.append(f'<text x="{0.5*(ax0+x_d7):.1f}" y="{ay0+13}" text-anchor="middle" font-size="8.5" font-weight="700" fill="#15803d">Selective On-Target Window (&lt;=3.33 uM)</text>')
    svg.append(f'<text x="{0.5*(x_d7+ax1):.1f}" y="{ay0+24}" text-anchor="middle" font-size="7.8" font-weight="700" fill="#b91c1c">10 uM</text>')
    svg.append(f'<text x="{0.5*(x_d7+ax1):.1f}" y="{ay0+34}" text-anchor="middle" font-size="7.8" font-weight="700" fill="#b91c1c">Tox</text>')

    for gv in [0.0, 0.5, 1.0, 1.5]:
        yg = y_gi(gv)
        dash = ' stroke-dasharray="4,3"' if gv in (0.5, 1.0) else ""
        col = "#dc2626" if gv == 1.0 else ("#64748b" if gv == 0.5 else "#e2e8f0")
        sw = "1.3" if gv == 1.0 else "1.0"
        svg.append(f'<line x1="{ax0}" y1="{yg:.1f}" x2="{ax1}" y2="{yg:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>')
        svg.append(f'<text x="{ax0-6}" y="{yg+3:.1f}" text-anchor="end" class="tick">{gv:.1f}</text>')

    svg.append(f'<text x="{ax0+4}" y="{y_gi(1.0)-5:.1f}" font-size="8.4" font-weight="700" fill="#dc2626">GI = 1.0 (Day-0 Seeding: Net Cytotoxicity Above)</text>')
    svg.append(f'<text x="{ax0+4}" y="{y_gi(0.5)-4:.1f}" font-size="8.2" fill="#475569">GI50 (50% Growth Inhibition)</text>')

    dose_lbls = ["1.5nM", "4.6nM", "14nM", "41nM", "123nM", "370nM", "1.1uM", "3.3uM", "10uM"]
    for k_i in [0, 2, 4, 5, 6, 7, 8]:
        xk = x_dose(k_i)
        svg.append(f'<line x1="{xk:.1f}" y1="{ay1}" x2="{xk:.1f}" y2="{ay1+4}" stroke="#64748b"/>')
        svg.append(f'<text x="{xk:.1f}" y="{ay1+14}" text-anchor="middle" font-size="8.1" fill="#475569">{dose_lbls[k_i]}</text>')

    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" stroke="#475569" stroke-width="1.1"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" stroke="#475569" stroke-width="1.1"/>')
    svg.append(f'<text x="{0.5*(ax0+ax1):.1f}" y="{ay1+28}" text-anchor="middle" class="axlbl">Concentration (144 h Head-to-Head Assay)</text>')
    svg.append(f'<text x="{px+15}" y="{0.5*(ay0+ay1):.1f}" text-anchor="middle" class="axlbl" transform="rotate(-90 {px+15} {0.5*(ay0+ay1):.1f})">Mean Normalized GI</text>')

    drug_styles = [
        ("Ipatasertib", "Ipatasertib (GDC-0068, Catalytic)", "#2563eb"),
        ("INY-03-041", "INY-03-041 (1st-Gen AKT PROTAC)", "#f59e0b"),
        ("INY-050-040", "INY-05-040 (2nd-Gen AKT PROTAC)", "#dc2626"),
    ]
    for d_key, _, col in drug_styles:
        prof = rw["per_drug"][d_key]["dose_profile"]
        # Solid line across selective doses 0..7, dashed line 7..8 into 10 uM tox zone
        pts_sel = " ".join(f"{x_dose(i):.1f},{y_gi(prof[i]['mean_GI']):.1f}" for i in range(8))
        svg.append(f'<polyline points="{pts_sel}" fill="none" stroke="{col}" stroke-width="2.4"/>')
        svg.append(
            f'<line x1="{x_dose(7):.1f}" y1="{y_gi(prof[7]["mean_GI"]):.1f}" '
            f'x2="{x_dose(8):.1f}" y2="{y_gi(prof[8]["mean_GI"]):.1f}" '
            f'stroke="{col}" stroke-width="1.9" stroke-dasharray="3,3" opacity="0.75"/>'
        )
        for i in range(9):
            fill_c = "#ffffff" if i == 8 else col
            svg.append(
                f'<circle cx="{x_dose(i):.1f}" cy="{y_gi(prof[i]["mean_GI"]):.1f}" r="3.3" '
                f'fill="{fill_c}" stroke="{col}" stroke-width="1.6"/>'
            )

    # Legend below A1
    for li, (d_key, lbl, col) in enumerate(drug_styles):
        ly = ay1 + 44 + li * 15
        m_le1 = rw["per_drug"][d_key]["mean_GI_le1_11uM"]
        svg.append(f'<line x1="{ax0}" y1="{ly-3}" x2="{ax0+18}" y2="{ly-3}" stroke="{col}" stroke-width="2.5"/>')
        svg.append(f'<circle cx="{ax0+9}" cy="{ly-3}" r="3.0" fill="{col}"/>')
        svg.append(f'<text x="{ax0+24}" y="{ly}" class="leg">{esc(lbl)} (mean &lt;=1.1uM: {m_le1:.3f})</text>')

    # Subpanel A2 (Right): Net Cytotoxicity Rates (GI > 1.0) & Chronos Pan-AKT Alignment
    svg.append(f'<text x="{px+378}" y="{py+63}" class="sec">On-Target Net Cytotoxicity (% GI &gt; 1.0)</text>')
    bx0, bx1 = px + 408, px + 672
    by0, by1 = py + 82, py + 278

    def y_pct(pct):
        return by1 - (pct / 55.0) * (by1 - by0)

    for pv in [0, 10, 20, 30, 40, 50]:
        yp = y_pct(pv)
        svg.append(f'<line x1="{bx0}" y1="{yp:.1f}" x2="{bx1}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="1.0"/>')
        svg.append(f'<text x="{bx0-5}" y="{yp+3:.1f}" text-anchor="end" class="tick">{pv}%</text>')

    svg.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by1}" stroke="#475569" stroke-width="1.1"/>')
    svg.append(f'<line x1="{bx0}" y1="{by1}" x2="{bx1}" y2="{by1}" stroke="#475569" stroke-width="1.1"/>')

    dose_bins = [
        (5, "370 nM", rw["cytostatic_to_cytotoxic_conversion"]["at_370nM_fisher_p"]),
        (6, "1.11 uM", rw["cytostatic_to_cytotoxic_conversion"]["at_1_11uM_fisher_p"]),
        (7, "3.33 uM", rw["cytostatic_to_cytotoxic_conversion"]["at_3_33uM_fisher_p"]),
    ]
    grp_w = (bx1 - bx0) / 3.0
    for gi_b, (d_idx, d_lbl, fp_val) in enumerate(dose_bins):
        gx_center = bx0 + (gi_b + 0.5) * grp_w
        for sub_i, (d_key, _, col) in enumerate(drug_styles):
            pct_v = rw["per_drug"][d_key]["dose_profile"][d_idx]["pct_cytotoxic_GI_gt_1"]
            bw = 18.0
            bx_bar = gx_center - 29.0 + sub_i * 20.0
            by_bar = y_pct(pct_v)
            bh_bar = max(1.5, by1 - by_bar)
            svg.append(f'<rect x="{bx_bar:.1f}" y="{by_bar:.1f}" width="{bw}" height="{bh_bar:.1f}" rx="2" fill="{col}"/>')
            svg.append(
                f'<text x="{bx_bar + 0.5*bw:.1f}" y="{by_bar-4:.1f}" text-anchor="middle" '
                f'font-size="8.0" font-weight="700" fill="{col}">{pct_v:.1f}%</text>'
            )
        svg.append(f'<text x="{gx_center:.1f}" y="{by1+14}" text-anchor="middle" class="axlbl">{d_lbl}</text>')
        svg.append(f'<text x="{gx_center:.1f}" y="{by0+10}" text-anchor="middle" font-size="8.0" font-weight="700" fill="#0f172a">p={fmt_p(fp_val)}</text>')

    # Callout Card below A2: Cytostatic->Cytotoxic Conversion & Chronos Pan-AKT CRISPR Alignment
    ca = p1["chronos_akt_crispr_alignment"]
    conv3 = rw["cytostatic_to_cytotoxic_conversion"]["at_3_33uM_count"]
    win_le1 = rw["iny05040_gt_ipatasertib_le1_11uM"]
    cy_card = py + 306
    svg.append(
        f'<rect x="{px+376}" y="{cy_card}" width="298" height="158" rx="8" '
        f'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.1"/>'
    )
    svg.append(
        f'<text x="{px+388}" y="{cy_card+19}" class="sec" fill="#0f172a">'
        f'Theorem 1 &amp; 4.1: On-Target Genetic Alignment</text>'
    )
    svg.append(
        f'<text x="{px+388}" y="{cy_card+37}" class="small">'
        f'• Sub-uM superiority (&lt;=1.11 uM): <tspan font-weight="700" fill="#dc2626">'
        f'{win_le1["count"]}/{n302} ({win_le1["pct"]:.1f}%)</tspan> lines</text>'
    )
    svg.append(
        f'<text x="{px+388}" y="{cy_card+53}" class="small">'
        f'• Cytostatic-&gt;Cytotoxic (&lt;=3.33 uM): <tspan font-weight="700" fill="#dc2626">'
        f'{conv3} cell lines rescued</tspan></text>'
    )
    svg.append(
        f'<text x="{px+388}" y="{cy_card+69}" class="small">'
        f'• AZ 288-line potency gain: <tspan font-weight="700" fill="#0f172a">'
        f'{p1["az_288_parametric_summary"]["geometric_mean_potency_fold_gain"]:.1f}x</tspan> '
        f'({p1["az_288_parametric_summary"]["iny05040_gt_ipatasertib_pGI50_count"]}/288 lines)</text>'
    )

    # Mini horizontal bars for Spearman r with DepMap Chronos max(-AKT1,-AKT2,-AKT3)
    svg.append(
        f'<text x="{px+388}" y="{cy_card+90}" font-size="8.9" font-weight="700" fill="#334155">'
        f'Correlation with Chronos Pan-AKT Knockout (N = {ca["n_cell_lines"]}):</text>'
    )
    akt_bars = [
        ("Ipatasertib (&lt;=1.1uM)", ca["ipatasertib_vs_max_AKT123_spearman_r"], ca["ipatasertib_vs_max_AKT123_p"], "#2563eb"),
        ("INY-05-040 (&lt;=1.1uM)", ca["iny05040_vs_max_AKT123_spearman_r"], ca["iny05040_vs_max_AKT123_p"], "#dc2626"),
        ("Residual Adv. (orth)", ca["delta_GI_le1uM_orth_vs_max_AKT123_spearman_r"], ca["delta_GI_le1uM_orth_vs_max_AKT123_p"], "#7c3aed"),
    ]
    for bi, (blbl, r_v, p_v, bcol) in enumerate(akt_bars):
        by_r = cy_card + 102 + bi * 18
        bw_r = max(2.0, (r_v / 0.40) * 105.0)
        svg.append(f'<text x="{px+492}" y="{by_r+9}" text-anchor="end" font-size="8.4" fill="#1e293b">{blbl}</text>')
        svg.append(f'<rect x="{px+498}" y="{by_r}" width="{bw_r:.1f}" height="11" rx="2" fill="{bcol}"/>')
        svg.append(
            f'<text x="{px+503+bw_r:.1f}" y="{by_r+9}" font-size="8.2" font-weight="700" fill="{bcol}">'
            f'r={r_v:+.3f} (p={fmt_p(p_v)})</text>'
        )

    # =========================================================================
    # PANEL B: Covariate Audit, Dual-MS Replication (ENSA, LSS) & Leak-Free CV
    # =========================================================================
    px, py, pw, ph = panels[1]
    cov = p1["confounder_and_covariate_audit"]
    rppa_map = {x["antibody"]: x for x in p1["rppa_phosphoproteomic_biomarkers"]["top_20_antibodies"]}
    dms_flag = p1["dual_ms_proteomics_replication"]["flagship_mechanistic_proteins"]
    dms_n_rep = p1["dual_ms_proteomics_replication"]["n_replicated_both_p05_same_sign"]
    cv_block = p1["leak_free_nested_cv_prediction"]

    svg.append(
        f'<text x="{px+16}" y="{py+23}" class="ptitle">'
        f'B. Dual-MS Replicated Stoichiometric Biomarkers ({dms_n_rep} Proteins) &amp; Leak-Free Out-of-Sample CV</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+40}" class="psub">'
        f'Deconfounding ABCB1 efflux isolates AKT flux, Bim, PP2A inhibitor ENSA &amp; sterol synthase LSS across ProCan + CCLE TMT</text>'
    )

    # Left Subpanel B1: Covariates + RPPA + Dual-MS Replicated Forest Plot
    svg.append(f'<text x="{px+16}" y="{py+63}" class="sec">Confounders, RPPA &amp; Dual-MS Replicated Predictors</text>')
    fx0, fx1 = px + 158, px + 402
    fy0, fy1 = py + 76, py + 456

    def x_corr(rv):
        # rv in [-0.55, +0.45]
        return fx0 + ((rv - (-0.55)) / 1.00) * (fx1 - fx0)

    xz_b = x_corr(0.0)
    for gv in [-0.4, -0.2, 0.0, 0.2, 0.4]:
        xg = x_corr(gv)
        col = "#334155" if gv == 0.0 else "#e2e8f0"
        sw = "1.2" if gv == 0.0 else "1.0"
        svg.append(f'<line x1="{xg:.1f}" y1="{fy0}" x2="{xg:.1f}" y2="{fy1-18}" stroke="{col}" stroke-width="{sw}"/>')
        svg.append(f'<text x="{xg:.1f}" y="{fy1-5}" text-anchor="middle" class="tick">{gv:+.1f}</text>')
    svg.append(f'<text x="{0.5*(fx0+fx1):.1f}" y="{fy1+10}" text-anchor="middle" class="axlbl">Spearman r with Clean Sub-uM PROTAC Advantage</text>')

    # Build ordered rows: (label, kind, r1, r2_opt, tag)
    forest_rows = [
        ("Doubling Time (h)", "cov", cov["doubling_time_h"]["spearman_r_delta_GI_le1_11uM"], None, "NS"),
        ("CRBN (E3 Ligase)", "cov", cov["CRBN"]["spearman_r_delta_GI_le1_11uM"], None, "NS"),
        ("VHL (E3 Control)", "cov", cov["VHL"]["spearman_r_delta_GI_le1_11uM"], None, "NS"),
        ("ABCB1 (MDR1 Efflux)", "efflux", cov["ABCB1"]["spearman_r_delta_GI_le1_11uM"], None, f"p={fmt_p(cov['ABCB1']['p_delta_GI_le1_11uM'])}"),
        ("RPPA: Akt_pT308", "rppa_pos", rppa_map["Akt_pT308"]["spearman_r_le1_11uM_orth"], None, f"q={fmt_p(rppa_map['Akt_pT308']['bh_fdr_le1_11uM'])}"),
        ("RPPA: TSC2_pT1462", "rppa_pos", rppa_map["Tuberin_pT1462"]["spearman_r_le1_11uM_orth"], None, f"q={fmt_p(rppa_map['Tuberin_pT1462']['bh_fdr_le1_11uM'])}"),
        ("RPPA: Akt_pS473", "rppa_pos", rppa_map["Akt_pS473"]["spearman_r_le1_11uM_orth"], None, f"q={fmt_p(rppa_map['Akt_pS473']['bh_fdr_le1_11uM'])}"),
        ("RPPA: Bim (Apoptosis)", "rppa_pos", rppa_map["Bim(CST2933)"]["spearman_r_le1_11uM_orth"], None, f"q={fmt_p(rppa_map['Bim(CST2933)']['bh_fdr_le1_11uM'])}"),
        ("MS: ENSA (PP2A Inh.)", "dual_pos", dms_flag["ENSA"]["procan_r_le1uM"], dms_flag["ENSA"]["ccle_tmt_r_le1uM"], f"FDR={fmt_p(dms_flag['ENSA']['stouffer_bh_fdr'])}"),
        ("MS: LSS (Sterol Syn.)", "dual_pos", dms_flag["LSS"]["procan_r_le1uM"], dms_flag["LSS"]["ccle_tmt_r_le1uM"], f"FDR={fmt_p(dms_flag['LSS']['stouffer_bh_fdr'])}"),
        ("MS: PARP1", "dual_pos", dms_flag["PARP1"]["procan_r_le1uM"], dms_flag["PARP1"]["ccle_tmt_r_le1uM"], f"FDR={fmt_p(dms_flag['PARP1']['stouffer_bh_fdr'])}"),
        ("RPPA: PKC-alpha", "rppa_neg", rppa_map["PKC-alpha"]["spearman_r_le1_11uM_orth"], None, f"q={fmt_p(rppa_map['PKC-alpha']['bh_fdr_le1_11uM'])}"),
        ("MS: ANXA1 (Bypass)", "dual_neg", dms_flag["ANXA1"]["procan_r_le1uM"], dms_flag["ANXA1"]["ccle_tmt_r_le1uM"], f"FDR={fmt_p(dms_flag['ANXA1']['stouffer_bh_fdr'])}"),
    ]

    row_step = (fy1 - 24 - fy0) / len(forest_rows)
    for ri, (rlbl, rkind, rv1, rv2, rtag) in enumerate(forest_rows):
        ry = fy0 + (ri + 0.5) * row_step
        svg.append(f'<text x="{fx0-6}" y="{ry+3:.1f}" text-anchor="end" class="gene">{esc(rlbl)}</text>')
        if rv2 is None:
            col = "#94a3b8" if rkind == "cov" else ("#ea580c" if rkind == "efflux" else ("#16a34a" if rkind == "rppa_pos" else "#2563eb"))
            x1_b = min(xz_b, x_corr(rv1))
            w_b = max(1.5, abs(x_corr(rv1) - xz_b))
            svg.append(f'<rect x="{x1_b:.1f}" y="{ry-5.5:.1f}" width="{w_b:.1f}" height="11" rx="2" fill="{col}"/>')
            if rv1 >= 0:
                tx, anch = x_corr(rv1) + 4, "start"
            else:
                tx, anch = xz_b + 5, "start"
            svg.append(f'<text x="{tx:.1f}" y="{ry+3:.1f}" text-anchor="{anch}" font-size="7.9" font-weight="700" fill="{col}">{rtag}</text>')
        else:
            # Dual MS bars: top half = Sanger ProCan DIA-MS, bottom half = Broad CCLE TMT-MS
            c_pro = "#dc2626" if rkind == "dual_pos" else "#0284c7"
            c_tmt = "#991b1b" if rkind == "dual_pos" else "#0369a1"
            x1_p, w_p = min(xz_b, x_corr(rv1)), max(1.5, abs(x_corr(rv1) - xz_b))
            x1_c, w_c = min(xz_b, x_corr(rv2)), max(1.5, abs(x_corr(rv2) - xz_b))
            svg.append(f'<rect x="{x1_p:.1f}" y="{ry-6.5:.1f}" width="{w_p:.1f}" height="5.8" rx="1.5" fill="{c_pro}"/>')
            svg.append(f'<rect x="{x1_c:.1f}" y="{ry+0.5:.1f}" width="{w_c:.1f}" height="5.8" rx="1.5" fill="{c_tmt}"/>')
            if rv1 >= 0:
                tx, anch = x_corr(max(rv1, rv2)) + 4, "start"
            else:
                tx, anch = xz_b + 5, "start"
            svg.append(f'<text x="{tx:.1f}" y="{ry+3:.1f}" text-anchor="{anch}" font-size="7.9" font-weight="700" fill="{c_tmt}">{rtag}</text>')

    # Right Subpanel B2: Leak-Free Stratified 5-Fold Nested Ridge CV Progression
    svg.append(f'<text x="{px+420}" y="{py+63}" class="sec">Leak-Free 5-Fold Nested CV (N = {cv_block["model0_clinical_lineage_dt_genotype"]["n_samples"]})</text>')
    cx0, cx1 = px + 446, px + 676
    cy0, cy1 = py + 82, py + 266

    models_cv = [
        ("M0: Genotype+DT", cv_block["model0_clinical_lineage_dt_genotype"], "#94a3b8"),
        ("M1: +ABCB1 &amp; E3", cv_block["model1_plus_abcb1_and_e3_ligase"], "#f59e0b"),
        ("M2A: +Pathway", cv_block["model2a_pre_step2c_canonical_pathway"], "#16a34a"),
        ("M2B: +In-Fold Omics", cv_block["model2b_inside_fold_multiomic_signaling"], "#dc2626"),
    ]

    # Top chart in B2: OOS Pearson r with 95% CI
    def y_cvr(rv):
        return cy1 - (max(0.0, rv) / 0.68) * (cy1 - cy0)

    for gv in [0.0, 0.2, 0.4, 0.6]:
        yg = y_cvr(gv)
        svg.append(f'<line x1="{cx0}" y1="{yg:.1f}" x2="{cx1}" y2="{yg:.1f}" stroke="#e2e8f0" stroke-width="1.0"/>')
        svg.append(f'<text x="{cx0-5}" y="{yg+3:.1f}" text-anchor="end" class="tick">{gv:.1f}</text>')
    svg.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy1}" stroke="#475569"/>')
    svg.append(f'<line x1="{cx0}" y1="{cy1}" x2="{cx1}" y2="{cy1}" stroke="#475569"/>')
    svg.append(f'<text x="{cx0+4}" y="{cy0+10}" font-size="8.4" font-weight="700" fill="#334155">Out-of-Sample Pearson r (95% Boot CI)</text>')

    cw = (cx1 - cx0) / 4.0
    for mi, (mlbl, m_obj, mcol) in enumerate(models_cv):
        mx = cx0 + (mi + 0.5) * cw
        rv = m_obj["oos_pearson_r"]
        lo_ci, hi_ci = m_obj["oos_pearson_r_ci95"]
        yb = y_cvr(rv)
        svg.append(f'<rect x="{mx-16:.1f}" y="{yb:.1f}" width="32" height="{max(1.5, cy1-yb):.1f}" rx="3" fill="{mcol}"/>')
        # Whisker
        y_lo, y_hi = y_cvr(max(0.0, lo_ci)), y_cvr(hi_ci)
        svg.append(f'<line x1="{mx:.1f}" y1="{y_hi:.1f}" x2="{mx:.1f}" y2="{y_lo:.1f}" stroke="#0f172a" stroke-width="1.3"/>')
        svg.append(f'<line x1="{mx-5:.1f}" y1="{y_hi:.1f}" x2="{mx+5:.1f}" y2="{y_hi:.1f}" stroke="#0f172a" stroke-width="1.3"/>')
        svg.append(f'<text x="{mx:.1f}" y="{y_hi-4:.1f}" text-anchor="middle" font-size="8.2" font-weight="700" fill="#0f172a">{rv:.3f}</text>')
        short_m = mlbl.split(":")[0]
        svg.append(f'<text x="{mx:.1f}" y="{cy1+13}" text-anchor="middle" class="axlbl">{short_m}</text>')

    # Bottom chart/table in B2: Cytotoxic Conversion ROC-AUC + Paired Bootstrap Gains
    ry_box = py + 292
    svg.append(
        f'<rect x="{px+420}" y="{ry_box}" width="258" height="172" rx="8" '
        f'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.1"/>'
    )
    svg.append(
        f'<text x="{px+430}" y="{ry_box+18}" class="sec">'
        f'Cytotoxic Rescue OOS ROC-AUC (&lt;=3.33 uM)</text>'
    )
    for mi, (mlbl, m_obj, mcol) in enumerate(models_cv):
        by_m = ry_box + 30 + mi * 22
        roc_v = m_obj["oos_cytotoxic_roc_auc"]
        roc_ci = m_obj["oos_cytotoxic_roc_ci95"]
        bw_m = max(4.0, ((roc_v - 0.50) / 0.40) * 100.0)
        svg.append(f'<text x="{px+524}" y="{by_m+10}" text-anchor="end" font-size="8.1" font-weight="600" fill="#1e293b">{mlbl}</text>')
        svg.append(f'<rect x="{px+530}" y="{by_m+1}" width="{bw_m:.1f}" height="12" rx="2" fill="{mcol}"/>')
        svg.append(
            f'<text x="{px+534+bw_m:.1f}" y="{by_m+10}" font-size="8.0" font-weight="700" fill="#0f172a">'
            f'{roc_v:.3f} [{roc_ci[0]:.2f}-{roc_ci[1]:.2f}]</text>'
        )

    d2a = cv_block["bootstrap_model2a_vs_model1"]
    d2b = cv_block["bootstrap_model2b_vs_model1"]
    svg.append(
        f'<text x="{px+430}" y="{ry_box+133}" class="small">'
        f'• M2A (Pathway) vs M1: <tspan font-weight="700" fill="#15803d">'
        f'dr={d2a["delta_pearson_r"]:+.3f} (p={d2a["delta_pearson_r_boot_p"]})</tspan></text>'
    )
    svg.append(
        f'<text x="{px+430}" y="{ry_box+149}" class="small">'
        f'• M2B (In-Fold Omics) vs M1: <tspan font-weight="700" fill="#dc2626">'
        f'dr={d2b["delta_pearson_r"]:+.3f} (p={d2b["delta_pearson_r_boot_p"]})</tspan></text>'
    )
    svg.append(
        f'<text x="{px+430}" y="{ry_box+164}" font-size="8.0" fill="#475569">'
        f'Dual-MS bars: top = ProCan DIA-MS, bottom = CCLE TMT-MS</text>'
    )

    # =========================================================================
    # PANEL C: Pan-Kinome PRISM x Chronos CRISPR Atlas (285 Pure Kinase Drugs)
    # =========================================================================
    px, py, pw, ph = panels[2]
    n_k = p2["n_pure_kinase_inhibitors"]
    n_pk = p2["n_unique_primary_kinases"]
    med_r = p2["median_spearman_r_best_target"]
    sc = p2["structural_class_comparison"]

    svg.append(
        f'<text x="{px+16}" y="{py+23}" class="ptitle">'
        f'C. Kinome-Wide Drug-CRISPR Non-Equivalence Atlas ({n_k} Pure Kinase Inhibitors, {n_pk} Kinases)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+40}" class="psub">'
        f'Theorem 4.1: Median Spearman r = {med_r:+.3f}; {p2["pct_weak_or_discordant_r_lt_0_15"]:.1f}% weak/discordant (r &lt; 0.15) &amp; {p2["pct_negative_r_lt_0"]:.1f}% inverted (r &lt; 0)</text>'
    )

    # Left Subpanel C1: Ranked S-Curve Waterfall of all 285 Kinase Inhibitors
    svg.append(f'<text x="{px+16}" y="{py+63}" class="sec">Ranked Catalytic vs. Genetic Concordance Across {n_k} Inhibitors</text>')
    kx0, kx1 = px + 54, px + 432
    ky0, ky1 = py + 78, py + 436

    def x_krank(idx):
        return kx0 + (idx / max(1, n_k - 1)) * (kx1 - kx0)

    def y_kr(rv):
        # rv in [-0.25, +0.55]
        return ky1 - ((rv - (-0.25)) / 0.80) * (ky1 - ky0)

    yz_k = y_kr(0.0)
    ymed_k = y_kr(med_r)
    for gv in [-0.2, 0.0, 0.2, 0.4]:
        yg = y_kr(gv)
        col = "#334155" if gv == 0.0 else "#e2e8f0"
        sw = "1.2" if gv == 0.0 else "1.0"
        svg.append(f'<line x1="{kx0}" y1="{yg:.1f}" x2="{kx1}" y2="{yg:.1f}" stroke="{col}" stroke-width="{sw}"/>')
        svg.append(f'<text x="{kx0-6}" y="{yg+3:.1f}" text-anchor="end" class="tick">{gv:+.1f}</text>')

    svg.append(f'<line x1="{kx0}" y1="{ymed_k:.1f}" x2="{kx1}" y2="{ymed_k:.1f}" stroke="#7c3aed" stroke-width="1.3" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{kx1-4}" y="{ymed_k-5:.1f}" text-anchor="end" font-size="8.4" font-weight="700" fill="#7c3aed">Kinome Median r = {med_r:+.3f}</text>')

    cls_colors = {
        "SingleAxis_Catalytic_RTK_Lipid": "#0d9488",
        "MultiDomain_Scaffold_Hub": "#dc2626",
        "CellCycle_MAPK_SerThr_Other": "#94a3b8",
    }
    bar_w_k = max(1.0, (kx1 - kx0) / n_k)
    for i, row in enumerate(kinome_rows):
        rv = row["spearman_r_best_target"]
        xk = x_krank(i)
        yk = y_kr(rv)
        y_top = min(yz_k, yk)
        h_k = max(1.0, abs(yk - yz_k))
        col = cls_colors.get(row["kinase_structural_class"], "#94a3b8")
        svg.append(f'<rect x="{xk:.1f}" y="{y_top:.1f}" width="{bar_w_k+0.3:.2f}" height="{h_k:.1f}" fill="{col}" opacity="0.88"/>')

    svg.append(f'<line x1="{kx0}" y1="{ky0}" x2="{kx0}" y2="{ky1}" stroke="#475569"/>')
    svg.append(f'<line x1="{kx0}" y1="{ky1}" x2="{kx1}" y2="{ky1}" stroke="#475569"/>')
    svg.append(f'<text x="{0.5*(kx0+kx1):.1f}" y="{ky1+18}" text-anchor="middle" class="axlbl">Rank Across {n_k} Pure Kinase Inhibitors (N &gt;= 200 Cell Lines Each)</text>')
    svg.append(f'<text x="{px+15}" y="{0.5*(ky0+ky1):.1f}" text-anchor="middle" class="axlbl" transform="rotate(-90 {px+15} {0.5*(ky0+ky1):.1f})">Spearman r (Drug 1-AUC vs. -Target CRISPR)</text>')

    # Annotate top concordant & bottom scaffold discordant exemplars dynamically
    top_ex = kinome_rows[0]
    bot_ex = kinome_rows[-1]
    svg.append(
        f'<text x="{kx0+8}" y="{y_kr(top_ex["spearman_r_best_target"])+4:.1f}" font-size="8.3" font-weight="700" fill="#0f766e">'
        f'• {esc(top_ex["drug"])} ({esc(top_ex["primary_kinase"])}, r={top_ex["spearman_r_best_target"]:+.2f})</text>'
    )
    if len(kinome_rows) > 4:
        ex2 = next((r for r in kinome_rows if r["primary_kinase"] == "PIK3CA"), kinome_rows[3])
        svg.append(
            f'<text x="{kx0+28}" y="{y_kr(ex2["spearman_r_best_target"])+14:.1f}" font-size="8.3" font-weight="700" fill="#0f766e">'
            f'• {esc(ex2["drug"])} ({esc(ex2["primary_kinase"])}, r={ex2["spearman_r_best_target"]:+.2f})</text>'
        )
    svg.append(
        f'<text x="{kx1-8}" y="{y_kr(bot_ex["spearman_r_best_target"])+12:.1f}" text-anchor="end" font-size="8.3" font-weight="700" fill="#b91c1c">'
        f'{esc(bot_ex["drug"])} ({esc(bot_ex["primary_kinase"])}/FAK, r={bot_ex["spearman_r_best_target"]:+.2f}) •</text>'
    )

    # Legend below C1
    leg_c = [
        ("Single-Axis RTK / Lipid Oncogene", "#0d9488"),
        ("Multi-Domain Scaffold Hub (FAK/IGF1R/SYK/JNK)", "#dc2626"),
        ("Other Ser/Thr &amp; Cell-Cycle", "#94a3b8"),
    ]
    for li, (llbl, lcol) in enumerate(leg_c):
        lx_i = kx0 + (0 if li < 2 else 235)
        ly_i = ky1 + 34 + (li if li < 2 else 0) * 14
        svg.append(f'<rect x="{lx_i}" y="{ly_i-8}" width="10" height="10" rx="2" fill="{lcol}"/>')
        svg.append(f'<text x="{lx_i+14}" y="{ly_i}" font-size="8.5" fill="#1e293b">{llbl}</text>')

    # Right Subpanel C2: Structural Class Comparison & PTK2/FAK Scaffold Breakdown
    svg.append(f'<text x="{px+450}" y="{py+63}" class="sec">Catalytic vs. Scaffold Kinases</text>')
    sx0, sx1 = px + 480, px + 670
    sy0, sy1 = py + 82, py + 276

    for gv in [-0.1, 0.0, 0.1, 0.2, 0.3]:
        yg = sy1 - ((gv - (-0.1)) / 0.45) * (sy1 - sy0)
        col = "#334155" if gv == 0.0 else "#e2e8f0"
        svg.append(f'<line x1="{sx0}" y1="{yg:.1f}" x2="{sx1}" y2="{yg:.1f}" stroke="{col}" stroke-width="1.0"/>')
        svg.append(f'<text x="{sx0-5}" y="{yg+3:.1f}" text-anchor="end" class="tick">{gv:+.1f}</text>')
    svg.append(f'<line x1="{sx0}" y1="{sy0}" x2="{sx0}" y2="{sy1}" stroke="#475569"/>')
    svg.append(f'<line x1="{sx0}" y1="{sy1}" x2="{sx1}" y2="{sy1}" stroke="#475569"/>')

    def y_sc(v):
        return sy1 - ((v - (-0.1)) / 0.45) * (sy1 - sy0)

    yz_sc = y_sc(0.0)
    cls_bars = [
        ("Single-Axis", f"(N={sc['single_axis_catalytic_n']})", sc["single_axis_mean_r"], sc["single_axis_median_r"], "#0d9488"),
        ("Scaffold Hub", f"(N={sc['multidomain_scaffold_n']})", sc["multidomain_scaffold_mean_r"], sc["multidomain_scaffold_median_r"], "#dc2626"),
    ]
    for ci, (cl1, cl2, c_mean, c_med, ccol) in enumerate(cls_bars):
        cx_b = sx0 + (ci + 0.5) * ((sx1 - sx0) / 2.0)
        yb = y_sc(c_mean)
        y_top = min(yz_sc, yb)
        hb = max(2.0, abs(yb - yz_sc))
        svg.append(f'<rect x="{cx_b-24:.1f}" y="{y_top:.1f}" width="48" height="{hb:.1f}" rx="3" fill="{ccol}"/>')
        svg.append(f'<text x="{cx_b:.1f}" y="{y_top-5:.1f}" text-anchor="middle" font-size="8.5" font-weight="700" fill="{ccol}">mean {c_mean:+.3f}</text>')
        svg.append(f'<text x="{cx_b:.1f}" y="{sy1+13}" text-anchor="middle" class="axlbl">{cl1}</text>')
        svg.append(f'<text x="{cx_b:.1f}" y="{sy1+24}" text-anchor="middle" class="small">{cl2} med {c_med:+.2f}</text>')

    svg.append(f'<text x="{0.5*(sx0+sx1):.1f}" y="{sy0+12}" text-anchor="middle" font-size="8.6" font-weight="700" fill="#0f172a">Welch p = {fmt_p(sc["welch_p"])}</text>')

    # Callout box below C2: PTK2 (FAK) & Non-Catalytic Scaffold Proof
    fak_rows = [r for r in kinome_rows if "PTK2" in r["annotated_kinases"]][:4]
    cy_fak = py + 314
    svg.append(f'<rect x="{px+450}" y="{cy_fak}" width="224" height="172" rx="8" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.1"/>')
    svg.append(f'<text x="{px+460}" y="{cy_fak+18}" class="sec">PTK2 (FAK) Scaffold Discordance</text>')
    svg.append(f'<text x="{px+460}" y="{cy_fak+33}" class="small">FERM/FAT scaffold survives ATP blockade:</text>')
    for fi, fr in enumerate(fak_rows):
        fy_f = cy_fak + 50 + fi * 20
        svg.append(
            f'<text x="{px+462}" y="{fy_f}" font-size="8.4" fill="#1e293b">'
            f'• <tspan font-weight="700">{esc(fr["drug"])}</tspan>: '
            f'<tspan font-weight="700" fill="#dc2626">r = {fr["spearman_r_best_target"]:+.3f}</tspan> (N={fr["n_lines"]})</text>'
        )
    svg.append(
        f'<text x="{px+460}" y="{cy_fak+140}" class="small">'
        f'• Positive FDR&lt;0.05: <tspan font-weight="700" fill="#0f172a">{p2["n_sig_positive_fdr05"]}/{n_k} ({p2["pct_sig_positive_fdr05"]:.1f}%)</tspan></text>'
    )
    svg.append(
        f'<text x="{px+460}" y="{cy_fak+156}" class="small">'
        f'• Inverted (r &lt; 0): <tspan font-weight="700" fill="#dc2626">{p2["n_negative_r_lt_0"]}/{n_k} ({p2["pct_negative_r_lt_0"]:.1f}%)</tspan></text>'
    )

    # =========================================================================
    # PANEL D: Three Canonical Modality Mechanisms (RAF Dimer, mTOR FRB, CDK6/4)
    # =========================================================================
    px, py, pw, ph = panels[3]
    raf = p3["raf_monomer_vs_dimer_paradox"]
    mtor = p3["mtor_allosteric_frb_vs_catalytic"]
    cdk = p3["cdk4_6_paralog_stoichiometry_vs_p16"]

    svg.append(
        f'<text x="{px+16}" y="{py+23}" class="ptitle">'
        f'D. Three Stoichiometric Mechanisms Govern Pan-Cancer Modality Inversion (Theorems 1, 2 &amp; 3)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{py+40}" class="psub">'
        f'Interfacial RAF dimer transactivation, branched mTORC1 FRB allostery, and dual-MS CDK6:CDK4 paralog stoichiometry</text>'
    )

    # Subpanel D1 (Top Full-Width Strip): RAF Monomer vs Pan-RAF Dimer Paradox in BRAF-mut vs RAS-mut Lines
    svg.append(f'<text x="{px+16}" y="{py+63}" class="sec">1. Interfacial Dimer Transactivation: RAF Monomer vs. Pan-RAF Dimer Inhibitors (PRISM Viability AUC)</text>')
    rx0, rx1 = px + 148, px + 668
    ry0, ry1 = py + 74, py + 214

    def x_rauc(av):
        # AUC in [0.55, 1.25]
        return rx0 + ((av - 0.55) / 0.70) * (rx1 - rx0)

    x1_dmso = x_rauc(1.0)
    svg.append(f'<rect x="{x1_dmso:.1f}" y="{ry0}" width="{rx1-x1_dmso:.1f}" height="{ry1-ry0}" fill="#fef2f2" opacity="0.8"/>')
    svg.append(f'<text x="{0.5*(x1_dmso+rx1):.1f}" y="{ry0+12}" text-anchor="middle" font-size="8.2" font-weight="700" fill="#b91c1c">Paradoxical Growth Surge (AUC &gt; 1.0)</text>')

    for gv in [0.6, 0.8, 1.0, 1.2]:
        xg = x_rauc(gv)
        col = "#dc2626" if gv == 1.0 else "#e2e8f0"
        sw = "1.3" if gv == 1.0 else "1.0"
        svg.append(f'<line x1="{xg:.1f}" y1="{ry0}" x2="{xg:.1f}" y2="{ry1}" stroke="{col}" stroke-width="{sw}"/>')
        svg.append(f'<text x="{xg:.1f}" y="{ry1+12}" text-anchor="middle" class="tick">{gv:.1f}</text>')

    raf_drugs = [
        ("dabrafenib", "Dabrafenib (Monomer)"),
        ("vemurafenib", "Vemurafenib (Monomer)"),
        ("lgx818", "Encorafenib (Monomer)"),
        ("az-628", "AZ-628 (Pan-RAF Dimer)"),
    ]
    r_step = (ry1 - ry0 - 12) / len(raf_drugs)
    for ri, (rk, rlbl) in enumerate(raf_drugs):
        ry_c = ry0 + 12 + (ri + 0.5) * r_step
        r_obj = raf[rk]
        b_auc = r_obj["braf_mut_mean_auc"]
        ras_auc = r_obj["ras_mut_mean_auc"]
        surge_pct = r_obj["ras_mut_pct_auc_gt_1_surge"]
        svg.append(f'<text x="{rx0-6}" y="{ry_c+3:.1f}" text-anchor="end" class="gene">{rlbl}</text>')
        svg.append(f'<line x1="{x_rauc(b_auc):.1f}" y1="{ry_c:.1f}" x2="{x_rauc(ras_auc):.1f}" y2="{ry_c:.1f}" stroke="#64748b" stroke-width="1.6"/>')
        svg.append(f'<circle cx="{x_rauc(b_auc):.1f}" cy="{ry_c:.1f}" r="4.5" fill="#2563eb"/>')
        ras_col = "#dc2626" if ras_auc > 1.0 else "#0d9488"
        svg.append(f'<circle cx="{x_rauc(ras_auc):.1f}" cy="{ry_c:.1f}" r="4.8" fill="{ras_col}"/>')
        svg.append(
            f'<text x="{x_rauc(ras_auc)+7:.1f}" y="{ry_c+3:.1f}" font-size="8.0" font-weight="700" fill="{ras_col}">'
            f'RAS AUC={ras_auc:.2f} ({surge_pct:.0f}% &gt;1)</text>'
        )

    svg.append(f'<circle cx="{rx0+10}" cy="{ry1+24}" r="4" fill="#2563eb"/>')
    svg.append(f'<text x="{rx0+18}" y="{ry1+27}" font-size="8.4" fill="#1e293b">BRAF-Hotspot Mutant (Monomer Oncogene)</text>')
    svg.append(f'<circle cx="{rx0+225}" cy="{ry1+24}" r="4" fill="#dc2626"/>')
    svg.append(f'<text x="{rx0+233}" y="{ry1+27}" font-size="8.4" fill="#1e293b">KRAS/NRAS-Hotspot (Dimer Transactivation; Vem vs AZ-628 p={fmt_p(raf["vemurafenib_vs_az628_ras_mut_welch"]["p"])})</text>')

    # Subpanel D2 (Bottom-Left of Panel D): mTOR FRB Rapalogs vs Catalytic ATP Inhibitors
    svg.append(f'<text x="{px+16}" y="{py+262}" class="sec">2. mTOR FRB Allosteric vs. Catalytic</text>')
    mx0, mx1 = px + 112, px + 332
    my0, my1 = py + 276, py + 468
    xz_m = mx0 + (0.12 / 0.42) * (mx1 - mx0)

    def x_mr(rv):
        # rv in [-0.12, +0.30]
        return mx0 + ((rv - (-0.12)) / 0.42) * (mx1 - mx0)

    for gv in [-0.1, 0.0, 0.1, 0.2]:
        xg = x_mr(gv)
        col = "#334155" if gv == 0.0 else "#e2e8f0"
        svg.append(f'<line x1="{xg:.1f}" y1="{my0}" x2="{xg:.1f}" y2="{my1}" stroke="{col}" stroke-width="1.0"/>')
        svg.append(f'<text x="{xg:.1f}" y="{my1+12}" text-anchor="middle" class="tick">{gv:+.1f}</text>')
    svg.append(f'<text x="{0.5*(mx0+mx1):.1f}" y="{my1+25}" text-anchor="middle" class="axlbl">Spearman r (RPTOR CRISPR / RPPA pS6)</text>')

    mtor_drugs = [
        ("everolimus", "Everolimus (FRB)"),
        ("temsirolimus", "Temsirolimus (FRB)"),
        ("sirolimus", "Sirolimus (FRB)"),
        ("azd2014", "AZD2014 (Catalytic)"),
        ("pp242", "PP242 (Catalytic)"),
    ]
    m_step = (my1 - my0) / len(mtor_drugs)
    for mi, (mk, mlbl) in enumerate(mtor_drugs):
        myc = my0 + (mi + 0.5) * m_step
        mo = mtor[mk]
        r_rp = mo["spearman_r_RPTOR_crispr"]
        r_s6 = mo["spearman_r_RPPA_S6_pS235_S236"]
        svg.append(f'<text x="{mx0-5}" y="{myc+3:.1f}" text-anchor="end" font-size="8.4" font-weight="600" fill="#0f172a">{mlbl}</text>')
        c1 = "#7c3aed" if "FRB" in mlbl else "#64748b"
        c2 = "#ec4899" if "FRB" in mlbl else "#94a3b8"
        svg.append(f'<rect x="{min(xz_m, x_mr(r_rp)):.1f}" y="{myc-7:.1f}" width="{max(1.5, abs(x_mr(r_rp)-xz_m)):.1f}" height="6" rx="1.5" fill="{c1}"/>')
        svg.append(f'<rect x="{min(xz_m, x_mr(r_s6)):.1f}" y="{myc+0.5:.1f}" width="{max(1.5, abs(x_mr(r_s6)-xz_m)):.1f}" height="6" rx="1.5" fill="{c2}"/>')

    # Subpanel D3 (Bottom-Right of Panel D): CDK6/CDK4 Paralog Ratio vs p16 Dual Bypass (Both MS Platforms!)
    svg.append(f'<text x="{px+354}" y="{py+262}" class="sec">3. CDK6:CDK4 Stoichiometry vs. p16 Bypass</text>')
    dx0, dx1 = px + 462, px + 674
    dy0, dy1 = py + 276, py + 468

    def x_cdkr(rv):
        # rv in [-0.35, +0.48]
        return dx0 + ((rv - (-0.35)) / 0.83) * (dx1 - dx0)

    xz_d = x_cdkr(0.0)
    for gv in [-0.2, 0.0, 0.2, 0.4]:
        xg = x_cdkr(gv)
        col = "#334155" if gv == 0.0 else "#e2e8f0"
        svg.append(f'<line x1="{xg:.1f}" y1="{dy0}" x2="{xg:.1f}" y2="{dy1}" stroke="{col}" stroke-width="1.0"/>')
        svg.append(f'<text x="{xg:.1f}" y="{dy1+12}" text-anchor="middle" class="tick">{gv:+.1f}</text>')
    svg.append(f'<text x="{0.5*(dx0+dx1):.1f}" y="{dy1+25}" text-anchor="middle" class="axlbl">Spearman r (ProCan DIA / CCLE TMT)</text>')

    cdk_rows = [
        ("Palb: CDK6/4->Disc", cdk["palbociclib"]["procan_dia_ms"]["r_log2_CDK6_CDK4_vs_discordance"], cdk["palbociclib"]["ccle_tmt_ms"]["r_log2_CDK6_CDK4_vs_discordance"], "#dc2626", "#991b1b"),
        ("Ribo: CDK6/4->Disc", cdk["ribociclib"]["procan_dia_ms"]["r_log2_CDK6_CDK4_vs_discordance"], cdk["ribociclib"]["ccle_tmt_ms"]["r_log2_CDK6_CDK4_vs_discordance"], "#dc2626", "#991b1b"),
        ("Abem: CDK6/4->Disc", cdk["abemaciclib"]["procan_dia_ms"]["r_log2_CDK6_CDK4_vs_discordance"], cdk["abemaciclib"]["ccle_tmt_ms"]["r_log2_CDK6_CDK4_vs_discordance"], "#dc2626", "#991b1b"),
        ("p16 -> Palbociclib", cdk["palbociclib"]["procan_dia_ms"]["r_CDKN2A_prot_vs_drug"], cdk["palbociclib"]["ccle_tmt_ms"]["r_CDKN2A_prot_vs_drug"], "#0284c7", "#0369a1"),
        ("p16 -> Dual CRISPR", cdk["palbociclib"]["procan_dia_ms"]["r_CDKN2A_prot_vs_dual_CDK46_crispr"], cdk["palbociclib"]["ccle_tmt_ms"]["r_CDKN2A_prot_vs_dual_CDK46_crispr"], "#0284c7", "#0369a1"),
    ]
    d_step = (dy1 - dy0) / len(cdk_rows)
    for di, (dlbl, rv_p, rv_c, cp, cc) in enumerate(cdk_rows):
        dyc = dy0 + (di + 0.5) * d_step
        svg.append(f'<text x="{dx0-5}" y="{dyc+3:.1f}" text-anchor="end" font-size="8.3" font-weight="600" fill="#0f172a">{dlbl}</text>')
        svg.append(f'<rect x="{min(xz_d, x_cdkr(rv_p)):.1f}" y="{dyc-7:.1f}" width="{max(1.5, abs(x_cdkr(rv_p)-xz_d)):.1f}" height="6" rx="1.5" fill="{cp}"/>')
        svg.append(f'<rect x="{min(xz_d, x_cdkr(rv_c)):.1f}" y="{dyc+0.5:.1f}" width="{max(1.5, abs(x_cdkr(rv_c)-xz_d)):.1f}" height="6" rx="1.5" fill="{cc}"/>')

    svg.append("</svg>")
    svg_str = "\n".join(svg)

    # Validate XML well-formedness before writing
    ET.fromstring(svg_str.encode("utf-8"))

    out_svg = os.path.join(FIG_DIR, "Figure4_PanCancer_DepMap_Validation.svg")
    with open(out_svg, "w", encoding="utf-8") as f:
        f.write(svg_str)

    print(f"Successfully rendered and XML-validated {out_svg} ({len(svg_str):,} bytes)")


if __name__ == "__main__":
    main()
