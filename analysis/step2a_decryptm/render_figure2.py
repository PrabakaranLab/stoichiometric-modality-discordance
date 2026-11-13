#!/usr/bin/env python3
"""
Generates Publication-Grade Vector Figure 2 (Figure2_decryptM_Validation.svg)
directly from Step 2A empirical outputs:
  - analysis/step2a_decryptm/results/step2a_summary_metrics.json
  - analysis/step2a_decryptm/results/flagship_case_studies.json
"""

import json
import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from curve_models import predict_m1, predict_m2

RES_DIR = os.path.join(SCRIPT_DIR, "results")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def esc(s: str) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def fmt_p(p: float) -> str:
    if p <= 0.0 or p < 1e-99:
        return "p < 1e-99"
    if p < 1e-3:
        exp = int(math.floor(math.log10(max(p, 1e-300))))
        mant = p / (10 ** exp)
        return f"p={mant:.1f}e{exp}"
    return f"p={p:.3f}"


def main():
    with open(os.path.join(RES_DIR, "step2a_summary_metrics.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    with open(os.path.join(RES_DIR, "flagship_case_studies.json"), "r", encoding="utf-8") as f:
        flagship = json.load(f)

    W, H = 1400, 1000
    svg = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica Neue, Arial, sans-serif">')
    svg.append("""
    <defs>
      <style>
        .title { font-size: 19.5px; font-weight: 700; fill: #0f172a; }
        .subtitle { font-size: 12.2px; fill: #475569; }
        .ptitle { font-size: 13.6px; font-weight: 700; fill: #0f172a; }
        .psub { font-size: 11px; fill: #475569; }
        .axlbl { font-size: 10.8px; font-weight: 600; fill: #334155; }
        .tick { font-size: 9.8px; fill: #475569; }
        .leg { font-size: 10.2px; fill: #1e293b; }
        .badge { font-size: 9.8px; font-weight: 700; }
        .small { font-size: 9.6px; fill: #475569; }
      </style>
    </defs>
    """)

    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append('<text x="24" y="33" class="title">Figure 2 | Empirical Validation of Stoichiometric Sequestration Paradoxes Across Acute Phosphoproteomes</text>')
    n_qual_tot = summary["biphasic_discovery_summary"]["total_quality_phosphopeptide_curves"]
    n_exp_val = summary["n_experiments_valid_anchored"]
    svg.append(f'<text x="24" y="52" class="subtitle">Multi-notch Orbitrap MS3 &amp; 10-dose decryptM validation across PXD021836 (BT-474, n = 4 replicates) and PXD037285 ({n_qual_tot:,} curves across {n_exp_val} anchored experiments)</text>')

    panels = [
        (20, 66, 668, 440),   # Panel A
        (706, 66, 674, 440),  # Panel B
        (20, 522, 668, 456),  # Panel C
        (706, 522, 674, 456), # Panel D
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>')

    # =========================================================================
    # PANEL A: PXD021836 Head-to-Head ATP-Competitive vs Allosteric AKT (Theorem 1)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+16}" y="{py+25}" class="ptitle">A. Theorem 1 Validation: ATP-Competitive vs. Allosteric AKT Inhibition (MS3, n = 4)</text>')
    svg.append(f'<text x="{px+16}" y="{py+42}" class="psub">PXD021836 (BT-474): Occupancy shielding hyperphosphorylates AKT2 while suppressing all direct substrates</text>')

    markers_meta = summary["pxd021836_akt_modality_validation"]["markers"]
    row_order = [
        ("AKT2 pS458 (C-term tail)", "AKT2 pS458 (Target)"),
        ("AKT1S1/PRAS40 pT246", "PRAS40 pT246 (Sub.)"),
        ("FOXO3 pS253", "FOXO3 pS253 (Sub.)"),
        ("CEP170 pS879", "CEP170 pS879 (Sub.)"),
        ("GSK3B pS9", "GSK3B pS9 (Sub.)"),
        ("RPS6KB1/p70S6K pS389", "p70S6K pS389 (mTOR)"),
        ("MAPK3/ERK1 pT202", "ERK1 pT202 (Relief)"),
    ]

    ax_x0, ax_x1 = px + 168, px + 532
    ax_y0, ax_y1 = py + 82, py + 394
    l2_min, l2_max = -3.0, 1.5

    def x_l2(val):
        v = max(l2_min, min(l2_max, val))
        return ax_x0 + (v - l2_min) / (l2_max - l2_min) * (ax_x1 - ax_x0)

    for tick_v, lbl in [(-3.0, "0.12x"), (-2.0, "0.25x"), (-1.0, "0.5x"), (0.0, "1.0x (DMSO)"), (1.0, "2.0x")]:
        tx = x_l2(tick_v)
        stroke = "#475569" if abs(tick_v) < 1e-6 else "#e2e8f0"
        sw = "1.5" if abs(tick_v) < 1e-6 else "1.0"
        svg.append(f'<line x1="{tx:.1f}" y1="{ax_y0-8}" x2="{tx:.1f}" y2="{ax_y1}" stroke="{stroke}" stroke-width="{sw}" stroke-dasharray="{"none" if abs(tick_v)<1e-6 else "3,3"}"/>')
        svg.append(f'<text x="{tx:.1f}" y="{ax_y1+16}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(f'<text x="{0.5*(ax_x0+ax_x1):.1f}" y="{ax_y1+35}" text-anchor="middle" class="axlbl">MS3 Phosphorylation Fold-Change vs. DMSO Control (log2 scale, mean +/- 95% CI)</text>')

    svg.append(f'<rect x="{px+112}" y="{py+52}" width="11" height="11" rx="2" fill="#d55e00"/>')
    svg.append(f'<text x="{px+128}" y="{py+61}" class="leg">AZD5363 / Capivasertib (ATP-Competitive)</text>')
    svg.append(f'<rect x="{px+394}" y="{py+52}" width="11" height="11" rx="2" fill="#0072b2"/>')
    svg.append(f'<text x="{px+410}" y="{py+61}" class="leg">MK-2206 (Allosteric PH-Domain)</text>')

    row_h = (ax_y1 - ax_y0) / len(row_order)
    zero_x = x_l2(0.0)
    for idx_r, (m_key, short_lbl) in enumerate(row_order):
        cy = ax_y0 + (idx_r + 0.5) * row_h
        if idx_r == 0:
            svg.append(f'<rect x="{px+10}" y="{cy - 0.46*row_h:.1f}" width="{pw-20}" height="{0.92*row_h:.1f}" rx="5" fill="#fff7ed" stroke="#fed7aa" stroke-width="1"/>')
        svg.append(f'<text x="{ax_x0-10}" y="{cy+4:.1f}" text-anchor="end" class="leg" font-weight="{"700" if idx_r==0 else "500"}">{esc(short_lbl)}</text>')
        mdata = markers_meta.get(m_key)
        if not mdata:
            continue
        for sub_i, (ch_name, col_hex) in enumerate([("AZD5363 (ATP-comp.)", "#d55e00"), ("MK-2206 (Allosteric)", "#0072b2")]):
            ch_d = mdata["channels"].get(ch_name)
            if not ch_d:
                continue
            by = cy - 8.5 + sub_i * 11
            ml2 = ch_d["mean_log2_fc"]
            bx = x_l2(ml2)
            x_left = min(zero_x, bx)
            b_wid = max(1.5, abs(bx - zero_x))
            svg.append(f'<rect x="{x_left:.1f}" y="{by-4.2:.1f}" width="{b_wid:.1f}" height="8.4" rx="2" fill="{col_hex}" opacity="0.88"/>')
            c0, c1 = x_l2(ch_d["ci95_log2"][0]), x_l2(ch_d["ci95_log2"][1])
            svg.append(f'<line x1="{c0:.1f}" y1="{by:.1f}" x2="{c1:.1f}" y2="{by:.1f}" stroke="#0f172a" stroke-width="1.2"/>')
            for r_lin in ch_d["rep_linear_ratios"]:
                rx = x_l2(math.log2(r_lin))
                svg.append(f'<circle cx="{rx:.1f}" cy="{by:.1f}" r="2.2" fill="#ffffff" stroke="#0f172a" stroke-width="0.9"/>')

        p_1v5 = mdata["azd5363_vs_mk2206_p"]
        if idx_r == 0:
            svg.append(f'<text x="{ax_x1+10}" y="{cy-2:.1f}" class="badge" fill="#c2410c">OPPOSITE SIGN</text>')
            svg.append(f'<text x="{ax_x1+10}" y="{cy+11:.1f}" class="small" font-weight="700">{esc(fmt_p(p_1v5))}</text>')
        elif idx_r in (1, 2, 3, 4, 5):
            svg.append(f'<text x="{ax_x1+10}" y="{cy+4:.1f}" class="small" fill="#047857">Both inhibit</text>')
        else:
            svg.append(f'<text x="{ax_x1+10}" y="{cy+4:.1f}" class="small" fill="#6d28d9">Both surge (relief)</text>')

    # =========================================================================
    # PANEL B: Synchronized MAPK Cascade Bell Wave in K562 + Imatinib (Theorem 3)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+16}" y="{py+25}" class="ptitle">B. Theorem 3 Validation: Synchronized MAPK Cascade Bell Wave (MS3, 11 Doses)</text>')
    svg.append(f'<text x="{px+16}" y="{py+42}" class="psub">K562 + Imatinib (30 min): MEK1/2 &amp; ERK1/2 surge at 3-10 nM then plummet &gt;80% (4/4 missed by decryptM)</text>')

    ima_targets = [
        ("MAP2K1", "MANS(ph)FVGTR", "MEK1/2 pS218/S222", "#e69f00"),
        ("MAPK1", "HTGFLT(ph)EYVATR", "ERK2 pT185", "#d55e00"),
        ("MAPK1", "HTGFLTEY(ph)VATR", "ERK2 pY187", "#0072b2"),
        ("MAPK3", "HTGFLTEY(ph)VATR", "ERK1 pY204", "#009e73"),
    ]
    ima_found = []
    for label_s_target in [t[2] for t in ima_targets]:
        for g_sub, seq_sub, label_s, col_s in ima_targets:
            if label_s != label_s_target:
                continue
            for k_id, obj in flagship.items():
                if obj["experiment"] == "ddPTM_K562_Imatinib_30min_R1" and g_sub in obj["gene"] and seq_sub in obj["mod_seq"] and obj["mod_seq"].count("(ph)") == 1:
                    if not any(x[0] == label_s for x in ima_found):
                        ima_found.append((label_s, col_s, obj))

    bx0, bx1 = px + 64, px + 648
    by0, by1 = py + 82, py + 388

    def x_dose_nm(d):
        lk = -2.35 if d <= 0.0 else math.log10(d)
        return bx0 + (lk - (-2.35)) / (4.0 - (-2.35)) * (bx1 - bx0)

    y_min_b, y_max_b = 0.0, 2.15

    def y_lin_b(val):
        v = max(y_min_b, min(y_max_b, val))
        return by1 - (v - y_min_b) / (y_max_b - y_min_b) * (by1 - by0)

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0]:
        yy = y_lin_b(yv)
        st_col = "#64748b" if abs(yv - 1.0) < 1e-6 else "#e2e8f0"
        svg.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx1}" y2="{yy:.1f}" stroke="{st_col}" stroke-width="{"1.4" if abs(yv-1.0)<1e-6 else "1.0"}" stroke-dasharray="{"4,3" if abs(yv-1.0)<1e-6 else "2,3"}"/>')
        svg.append(f'<text x="{bx0-8}" y="{yy+3.5:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')

    for dv, dlbl in [(0.0, "DMSO"), (0.03, "0.03"), (0.3, "0.3"), (3.0, "3"), (10.0, "10"), (100.0, "100"), (1000.0, "1,000"), (10000.0, "10,000")]:
        xx = x_dose_nm(dv)
        svg.append(f'<line x1="{xx:.1f}" y1="{by1}" x2="{xx:.1f}" y2="{by1+5}" stroke="#475569"/>')
        svg.append(f'<text x="{xx:.1f}" y="{by1+17}" text-anchor="middle" class="tick">{dlbl}</text>')

    svg.append(f'<text x="{0.5*(bx0+bx1):.1f}" y="{by1+36}" text-anchor="middle" class="axlbl">Imatinib Concentration (nM, 30 min MS3)</text>')
    svg.append(f'<text x="{px+18}" y="{0.5*(by0+by1):.1f}" text-anchor="middle" transform="rotate(-90 {px+18} {0.5*(by0+by1):.1f})" class="axlbl">Relative Phosphorylation (vs. DMSO)</text>')

    zx0, zx1 = x_dose_nm(1.0), x_dose_nm(30.0)
    svg.append(f'<rect x="{zx0:.1f}" y="{by0}" width="{zx1-zx0:.1f}" height="{by1-by0}" fill="#fef3c7" opacity="0.42"/>')
    svg.append(f'<text x="{0.5*(zx0+zx1):.1f}" y="{by0+14}" text-anchor="middle" class="badge" fill="#b45309">Paradoxical Surge</text>')

    dense_d = [0.0] + [10 ** (-1.6 + i * (5.6 / 90.0)) for i in range(91)]
    # Legend box placed strictly in upper-right >80 nM zone where all 4 curves have already dropped <0.65x
    lx_box = bx1 - 216
    svg.append(f'<rect x="{lx_box-6}" y="{by0+4}" width="220" height="128" rx="6" fill="#ffffff" opacity="0.94" stroke="#e2e8f0"/>')

    for idx_c, (lbl_c, col_c, obj) in enumerate(ima_found):
        m2p = tuple(obj["m2_params"])
        yh2_dense = [2.0 ** z for z in predict_m2(m2p, tuple(dense_d))]
        pts_str = " ".join(f"{x_dose_nm(d):.1f},{y_lin_b(y):.1f}" for d, y in zip(dense_d, yh2_dense))
        svg.append(f'<polyline fill="none" stroke="{col_c}" stroke-width="2.3" points="{pts_str}"/>')

        if "ERK2 pT185" in lbl_c:
            m1p = tuple(obj["m1_params"])
            yh1_dense = [2.0 ** z for z in predict_m1(m1p, tuple(dense_d))]
            pts_m1 = " ".join(f"{x_dose_nm(d):.1f},{y_lin_b(y):.1f}" for d, y in zip(dense_d, yh1_dense))
            svg.append(f'<polyline fill="none" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,4" points="{pts_m1}"/>')

        for d, y_obs in zip(obj["doses"], obj["obs_linear"]):
            svg.append(f'<circle cx="{x_dose_nm(d):.1f}" cy="{y_lin_b(y_obs):.1f}" r="3.5" fill="{col_c}" stroke="#ffffff" stroke-width="1.0"/>')

        ly = by0 + 20 + idx_c * 19
        svg.append(f'<line x1="{lx_box}" y1="{ly-3}" x2="{lx_box+16}" y2="{ly-3}" stroke="{col_c}" stroke-width="2.4"/>')
        svg.append(f'<circle cx="{lx_box+8}" cy="{ly-3}" r="3.0" fill="{col_c}"/>')
        svg.append(f'<text x="{lx_box+21}" y="{ly}" class="small" fill="#0f172a">{esc(lbl_c)} (R²={obj["r2_m2"]:.2f}, dAIC={obj["daic_m1_minus_m2"]:+.1f})</text>')

    svg.append(f'<line x1="{lx_box}" y1="{by0+96}" x2="{lx_box+16}" y2="{by0+96}" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,4"/>')
    svg.append(f'<text x="{lx_box+21}" y="{by0+99}" class="small">4PL Hill Fit (misses low-dose peak)</text>')
    svg.append(f'<rect x="{lx_box}" y="{by0+107}" width="208" height="20" rx="4" fill="#fee2e2" stroke="#fca5a5"/>')
    svg.append(f'<text x="{lx_box+104}" y="{by0+121}" text-anchor="middle" class="badge" fill="#991b1b">decryptM: "unregulated" (4 / 4)</text>')

    # =========================================================================
    # PANEL C: Target->Substrate Propagation (SRC pY419 -> EGFR pY869) & ERBB2 Tail Split
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+16}" y="{py+25}" class="ptitle">C. Target-to-Substrate Propagation (MS3 Replicates) &amp; Intramolecular Tail Discordance</text>')
    svg.append(f'<text x="{px+16}" y="{py+42}" class="psub">Left: A431 + Dasatinib SRC pY419 -&gt; EGFR pY869 | Right: BT-474 + Lapatinib ERBB2 C-terminus</text>')

    c1_x0, c1_x1 = px + 56, px + 328
    c_y0, c_y1 = py + 86, py + 400

    src_reps = []
    egfr869_reps = []
    for k_id, obj in sorted(flagship.items()):
        if "3_EGFR_Inhibitors_Curves" in obj["exp_uid"] and "A431_Dasatinib_30min_R" in obj["experiment"]:
            if obj["mod_seq"] == "LIEDNEY(ph)TAR":
                src_reps.append(obj)
            elif obj["mod_seq"] == "LLGAEEKEY(ph)HAEGGK":
                egfr869_reps.append(obj)

    def x_c1(d):
        lk = -2.35 if d <= 0.0 else math.log10(d)
        return c1_x0 + (lk - (-2.35)) / (4.0 - (-2.35)) * (c1_x1 - c1_x0)

    def y_c1(v):
        vv = max(0.0, min(2.6, v))
        return c_y1 - (vv / 2.6) * (c_y1 - c_y0)

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = y_c1(yv)
        svg.append(f'<line x1="{c1_x0}" y1="{yy:.1f}" x2="{c1_x1}" y2="{yy:.1f}" stroke="{"#64748b" if abs(yv-1.0)<1e-6 else "#e2e8f0"}" stroke-dasharray="{"4,3" if abs(yv-1.0)<1e-6 else "2,3"}"/>')
        svg.append(f'<text x="{c1_x0-6}" y="{yy+3.5:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')
    for dv, dlbl in [(0.0, "0"), (0.3, "0.3"), (3.0, "3"), (30.0, "30"), (300.0, "300"), (10000.0, "10k")]:
        xx = x_c1(dv)
        svg.append(f'<text x="{xx:.1f}" y="{c_y1+16}" text-anchor="middle" class="tick">{dlbl}</text>')
    svg.append(f'<text x="{0.5*(c1_x0+c1_x1):.1f}" y="{c_y1+35}" text-anchor="middle" class="axlbl">Dasatinib (nM, A431 MS3 Replicates)</text>')

    for series_list, col_s, lbl_s, ly_off in [
        (src_reps, "#d55e00", f"SRC pY419 Target (n={len(src_reps)} MS3 reps)", 0),
        (egfr869_reps, "#0072b2", f"EGFR pY869 SRC Sub. (n={len(egfr869_reps)} reps)", 18),
    ]:
        if not series_list:
            continue
        d_ref = series_list[0]["doses"]
        # Faint individual biological replicate traces + bold mean
        for rep_obj in series_list:
            if len(rep_obj["obs_linear"]) == len(d_ref):
                pts_r = " ".join(f"{x_c1(d):.1f},{y_c1(v):.1f}" for d, v in zip(d_ref, rep_obj["obs_linear"]))
                svg.append(f'<polyline fill="none" stroke="{col_s}" stroke-width="1.0" opacity="0.28" points="{pts_r}"/>')
        means = []
        for i in range(len(d_ref)):
            vals = [s["obs_linear"][i] for s in series_list if len(s["obs_linear"]) == len(d_ref)]
            means.append(sum(vals) / len(vals))
        pts_m = " ".join(f"{x_c1(d):.1f},{y_c1(m):.1f}" for d, m in zip(d_ref, means))
        svg.append(f'<polyline fill="none" stroke="{col_s}" stroke-width="2.4" points="{pts_m}"/>')
        for d, m in zip(d_ref, means):
            svg.append(f'<circle cx="{x_c1(d):.1f}" cy="{y_c1(m):.1f}" r="3.1" fill="{col_s}" stroke="#ffffff" stroke-width="0.8"/>')
        svg.append(f'<line x1="{c1_x0+74}" y1="{c_y0+10+ly_off}" x2="{c1_x0+90}" y2="{c_y0+10+ly_off}" stroke="{col_s}" stroke-width="2.4"/>')
        svg.append(f'<text x="{c1_x0+95}" y="{c_y0+13+ly_off}" class="small" fill="#0f172a">{esc(lbl_s)}</text>')

    # Right subpanel: BT-474 Lapatinib ERBB2 C-terminal peptide GTPTAENPEYLGLDVPV (pT1240 vs pY1248)
    c2_x0, c2_x1 = px + 384, px + 650
    her2_t = None
    her2_y = None
    for k_id, obj in flagship.items():
        if obj["experiment"] == "ddPTM_BT-474_Lapatinib_2h_R1":
            if obj["mod_seq"] == "GT(ph)PTAENPEYLGLDVPV":
                her2_t = obj
            elif obj["mod_seq"] == "GTPTAENPEY(ph)LGLDVPV":
                her2_y = obj

    def x_c2(d):
        lk = -0.6 if d <= 0.0 else math.log10(d)
        return c2_x0 + (lk - (-0.6)) / (4.0 - (-0.6)) * (c2_x1 - c2_x0)

    def y_c2(v):
        vv = max(0.0, min(3.35, v))
        return c_y1 - (vv / 3.35) * (c_y1 - c_y0)

    for yv in [0.0, 1.0, 2.0, 3.0]:
        yy = y_c2(yv)
        svg.append(f'<line x1="{c2_x0}" y1="{yy:.1f}" x2="{c2_x1}" y2="{yy:.1f}" stroke="{"#64748b" if abs(yv-1.0)<1e-6 else "#e2e8f0"}" stroke-dasharray="{"4,3" if abs(yv-1.0)<1e-6 else "2,3"}"/>')
        svg.append(f'<text x="{c2_x0-6}" y="{yy+3.5:.1f}" text-anchor="end" class="tick">{yv:.1f}x</text>')
    for dv, dlbl in [(0.0, "0"), (3.0, "3"), (30.0, "30"), (300.0, "300"), (3000.0, "3k"), (10000.0, "10k")]:
        xx = x_c2(dv)
        svg.append(f'<text x="{xx:.1f}" y="{c_y1+16}" text-anchor="middle" class="tick">{dlbl}</text>')
    svg.append(f'<text x="{0.5*(c2_x0+c2_x1):.1f}" y="{c_y1+35}" text-anchor="middle" class="axlbl">Lapatinib (nM, BT-474, Same ERBB2 Tail)</text>')

    dense_lap = [0.0] + [10 ** (0.0 + i * (4.0 / 70.0)) for i in range(71)]
    for obj, col_s, lbl_s, ly_off in [
        (her2_t, "#cc79a7", "ERBB2 pT1240 (3.07x Bell, missed)", 0),
        (her2_y, "#009e73", "ERBB2 pY1248 (0.09x Autophos.)", 18),
    ]:
        if not obj:
            continue
        yh = [2.0 ** z for z in predict_m2(tuple(obj["m2_params"]), tuple(dense_lap))]
        pts = " ".join(f"{x_c2(d):.1f},{y_c2(y):.1f}" for d, y in zip(dense_lap, yh))
        svg.append(f'<polyline fill="none" stroke="{col_s}" stroke-width="2.3" points="{pts}"/>')
        for d, yo in zip(obj["doses"], obj["obs_linear"]):
            svg.append(f'<circle cx="{x_c2(d):.1f}" cy="{y_c2(yo):.1f}" r="3.4" fill="{col_s}" stroke="#ffffff" stroke-width="0.9"/>')
        svg.append(f'<line x1="{c2_x0+6}" y1="{c_y0+10+ly_off}" x2="{c2_x0+22}" y2="{c_y0+10+ly_off}" stroke="{col_s}" stroke-width="2.4"/>')
        svg.append(f'<text x="{c2_x0+26}" y="{c_y0+13+ly_off}" class="small" fill="#0f172a">{esc(lbl_s)}</text>')

    # =========================================================================
    # PANEL D: Global Blind Spot, Out-of-Sample R3/MS3 & Theorem 3A/3B Forest Plot
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+16}" y="{py+25}" class="ptitle">D. Proteome-Wide Blind Spot, Out-of-Sample Test &amp; Structural Enrichments</text>')
    emp_fdr_pct = 100.0 * summary["parametric_monotonic_null_audit"]["estimated_empirical_fdr"]
    svg.append(f'<text x="{px+16}" y="{py+42}" class="psub">BH q_mod &lt; 0.01 (50k monotonic-null FDR = {emp_fdr_pct:.2f}%): MS3 generalization &amp; Theorem 3A/3B enrichments</text>')

    bsum = summary["biphasic_discovery_summary"]
    tot_biph = bsum["validated_biphasic_135x_total"]
    missed_biph = bsum["biphasic_135x_missed_by_decryptm"]
    missed_pct = 100.0 * bsum["biphasic_135x_missed_fraction"]

    oos_ms3_xfer = summary["out_of_sample_generalization"]["k562_dasatinib_ms2_vs_ms3_concordance"]["train_ms2_predict_ms3_test"]
    oos_ms3_rep = summary["out_of_sample_generalization"]["k562_ms3_triplicates_train_r1_val_r2_test_r3"]

    kpi_y = py + 56
    svg.append(f'<rect x="{px+16}" y="{kpi_y}" width="310" height="86" rx="7" fill="#fef2f2" stroke="#fecaca"/>')
    svg.append(f'<text x="{px+28}" y="{kpi_y+21}" class="axlbl" fill="#991b1b">decryptM Monotonic Sigmoid Blind Spot</text>')
    svg.append(f'<text x="{px+28}" y="{kpi_y+48}" font-size="21" font-weight="800" fill="#b91c1c">{missed_biph:,} / {tot_biph:,} ({missed_pct:.1f}%)</text>')
    svg.append(f'<text x="{px+28}" y="{kpi_y+69}" class="small">Validated biphasic curves missed as "unregulated"</text>')

    svg.append(f'<rect x="{px+340}" y="{kpi_y}" width="318" height="86" rx="7" fill="#eff6ff" stroke="#bfdbfe"/>')
    svg.append(f'<text x="{px+352}" y="{kpi_y+21}" class="axlbl" fill="#1e40af">Out-of-Sample MS3 &amp; Replicate Prediction</text>')
    if oos_ms3_xfer:
        r1_m = oos_ms3_xfer["test_rmse_m1_hill_ci95"][0]
        r2_m = oos_ms3_xfer["test_rmse_m2_rational_ci95"][0]
        win_pct = 100.0 * oos_ms3_xfer["m2_outperforms_m1_win_rate"]
        svg.append(f'<text x="{px+352}" y="{kpi_y+45}" font-size="13.8" font-weight="800" fill="#1d4ed8">MS2-&gt;MS3 RMSE: {r1_m:.3f} -&gt; {r2_m:.3f} ({win_pct:.0f}% wins)</text>')
    if oos_ms3_rep:
        rep_win = 100.0 * oos_ms3_rep["m2_outperforms_m1_win_rate"]
        svg.append(f'<text x="{px+352}" y="{kpi_y+68}" class="small">MS2-&gt;MS3 ({esc(fmt_p(oos_ms3_xfer["paired_p_value"]))}) | MS3 R1-&gt;R3: {rep_win:.0f}% wins ({esc(fmt_p(oos_ms3_rep["paired_p_value"]))})</text>')

    enr = summary["structural_enrichments_theorems_3a_3b"]
    rec_a431 = summary["out_of_sample_generalization"]["a431_quadruplicate_recurrence"]
    rec_ms3 = summary["out_of_sample_generalization"]["k562_dasatinib_ms2_vs_ms3_concordance"]

    forest_rows = [
        ("K562 Cross-Platform Concordance (MS2 vs MS3)", rec_ms3["odds_ratio"], rec_ms3["ci95"], rec_ms3["fisher_p_value"], "#0369a1"),
        ("A431 Quadruplicate Recurrence (R1+R2 vs R3+R4)", rec_a431["odds_ratio"], rec_a431["ci95"], rec_a431["fisher_p_value"], "#0f766e"),
        ("Thm 3A: S1 Bell | Sibling S2 Down (Zero MC)", enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down_ZeroMissedCleavage"]["odds_ratio"], enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down_ZeroMissedCleavage"]["ci95"], enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down_ZeroMissedCleavage"]["p_value"], "#b45309"),
        ("Thm 3A: S1 Bell | Sibling S2 Down (All Sites)", enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down"]["odds_ratio"], enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down"]["ci95"], enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down"]["p_value"], "#d97706"),
        ("Thm 3A: S1 Biphasic | Sibling S2 Regulated", enr["Theorem3A_S1_Biphasic_Given_Sibling_S2_Regulated"]["odds_ratio"], enr["Theorem3A_S1_Biphasic_Given_Sibling_S2_Regulated"]["ci95"], enr["Theorem3A_S1_Biphasic_Given_Sibling_S2_Regulated"]["p_value"], "#c2410c"),
        ("Thm 3B: Signaling Hubs (Stringent >=1.5x Bell)", enr["Theorem3B_SignalingHubs_StringentBell_vs_AllPhospho"]["odds_ratio"], enr["Theorem3B_SignalingHubs_StringentBell_vs_AllPhospho"]["ci95"], enr["Theorem3B_SignalingHubs_StringentBell_vs_AllPhospho"]["p_value"], "#6d28d9"),
        ("Thm 3B: Signaling Hubs (All Paradoxical Bells)", enr["Theorem3B_SignalingHubs_BellSurge_vs_AllPhospho"]["odds_ratio"], enr["Theorem3B_SignalingHubs_BellSurge_vs_AllPhospho"]["ci95"], enr["Theorem3B_SignalingHubs_BellSurge_vs_AllPhospho"]["p_value"], "#7c3aed"),
    ]

    fx0, fx1 = px + 292, px + 522
    fy0, fy1 = py + 166, py + 410
    max_lor = max(math.log10(max(r[2][1], 2.0)) for r in forest_rows)
    lor_lo, lor_hi = -0.20, max(0.85, min(2.0, max_lor * 1.08))

    def x_or(or_val):
        lv = max(lor_lo, min(lor_hi, math.log10(max(or_val, 1e-3))))
        return fx0 + (lv - lor_lo) / (lor_hi - lor_lo) * (fx1 - fx0)

    for tv in [1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0]:
        if math.log10(tv) > lor_hi or math.log10(tv) < lor_lo:
            continue
        tx = x_or(tv)
        svg.append(f'<line x1="{tx:.1f}" y1="{fy0-6}" x2="{tx:.1f}" y2="{fy1}" stroke="{"#334155" if abs(tv-1.0)<1e-6 else "#e2e8f0"}" stroke-width="{"1.5" if abs(tv-1.0)<1e-6 else "1.0"}" stroke-dasharray="{"none" if abs(tv-1.0)<1e-6 else "3,3"}"/>')
        svg.append(f'<text x="{tx:.1f}" y="{fy1+15}" text-anchor="middle" class="tick">{tv:g}x</text>')
    svg.append(f'<text x="{0.5*(fx0+fx1):.1f}" y="{fy1+34}" text-anchor="middle" class="axlbl">Enrichment Odds Ratio (log scale, 95% CI)</text>')

    frow_h = (fy1 - fy0) / len(forest_rows)
    for ir, (flbl, or_v, ci_v, pv, fcol) in enumerate(forest_rows):
        cy = fy0 + (ir + 0.5) * frow_h
        if ir % 2 == 0:
            svg.append(f'<rect x="{px+12}" y="{cy-0.46*frow_h:.1f}" width="{pw-24}" height="{0.92*frow_h:.1f}" rx="4" fill="#f8fafc"/>')
        svg.append(f'<text x="{fx0-8}" y="{cy+3.5:.1f}" text-anchor="end" class="small" fill="#0f172a">{esc(flbl)}</text>')
        cx_pt = x_or(or_v)
        cx_lo = x_or(ci_v[0])
        cx_hi = x_or(ci_v[1])
        svg.append(f'<line x1="{cx_lo:.1f}" y1="{cy:.1f}" x2="{cx_hi:.1f}" y2="{cy:.1f}" stroke="{fcol}" stroke-width="2.2"/>')
        svg.append(f'<circle cx="{cx_pt:.1f}" cy="{cy:.1f}" r="4.3" fill="{fcol}" stroke="#ffffff" stroke-width="1.0"/>')
        svg.append(f'<text x="{fx1+8}" y="{cy+3.5:.1f}" class="small" font-weight="600" fill="#0f172a">{or_v:.2f}x ({esc(fmt_p(pv))})</text>')

    svg.append("</svg>")
    out_svg = os.path.join(FIG_DIR, "Figure2_decryptM_Validation.svg")
    with open(out_svg, "w", encoding="utf-8") as f:
        f.write("\n".join(svg))
    print("Saved SVG figure:", out_svg)


if __name__ == "__main__":
    main()
