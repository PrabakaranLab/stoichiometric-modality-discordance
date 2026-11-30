#!/usr/bin/env python3
"""
Generate Figures 1-4 as traditional, minimalist matplotlib vector PDFs and SVGs
directly from exact mass-action ODE solutions and processed empirical datasets.

Visual design matches standard academic biophysics / systems biology style:
  - Plain white canvas, top and right spines removed, outward ticks
  - Muted colorblind-safe academic palette, frame-free legends
  - Lowercase bold panel letters (a, b, c, ...) outside upper-left of axes
  - Zero dashboard banners, zero KPI callout cards, zero exclamation marks
"""

import csv
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "theory"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "step2a_decryptm"))

import verify_theorems as vt
from curve_models import predict_m1, predict_m2

OUT_DIRS = [
    os.path.join(ROOT, "figures"),
    os.path.join(ROOT, "manuscript", "figures"),
]
for d in OUT_DIRS:
    os.makedirs(d, exist_ok=True)

# Muted academic palette (matching drift-barrier-width figure aesthetic)
BLUE = "#2b5c8f"
RED = "#b33c2e"
TEAL = "#2e7d6b"
OCHRE = "#c87d20"
PLUM = "#6c4f7d"
SLATE = "#666666"
LIGHT_GREY = "#cccccc"
DARK = "#222222"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.4,
    "axes.titlesize": 9.2,
    "axes.titleweight": "normal",
    "axes.labelsize": 8.6,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.minor.width": 0.55,
    "ytick.minor.width": 0.55,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 3.2,
    "ytick.major.size": 3.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def style_ax(ax, panel_letter=None, letter_xy=(-0.14, 1.06)):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(DARK)
    ax.spines["bottom"].set_color(DARK)
    ax.tick_params(colors=DARK)
    if panel_letter is not None:
        ax.text(
            letter_xy[0],
            letter_xy[1],
            panel_letter,
            transform=ax.transAxes,
            fontsize=10.5,
            fontweight="bold",
            va="bottom",
            ha="left",
            color=DARK,
        )


def save_both(fig, stem):
    for d in OUT_DIRS:
        fig.savefig(os.path.join(d, f"{stem}.pdf"), bbox_inches="tight")
        fig.savefig(os.path.join(d, f"{stem}.svg"), bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {stem}.pdf and {stem}.svg")


# =============================================================================
# FIGURE 1: Exact Mass-Action Theorems (2x2 Grid, panels a-d)
# =============================================================================
def build_figure1():
    t1 = vt.simulate_theorem1_dose_curves()
    t1b = vt.simulate_theorem1b_washout_rebound()
    t2 = vt.simulate_theorem2_branched_inversion()
    t3 = vt.simulate_theorem3_multisite_and_docking_biphasic()

    fig = plt.figure(figsize=(8.6, 6.5))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.30)

    # Panel a: Theorem 1 (Phosphatase shielding vs depletion)
    ax = fig.add_subplot(gs[0, 0])
    style_ax(ax, "a")
    occ = [r for r in t1["occupancy"] if r["dose"] > 0]
    bip = [r for r in t1["biphasic_partial_shield"] if r["dose"] > 0]
    pro = [r for r in t1["protac"] if r["dose"] > 0]

    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")
    ax.plot([r["dose"] for r in occ], [r["x_fold"] for r in occ], color=RED, lw=1.7,
            label=r"Shielded inhibitor ($\beta_I=0$): target $x$")
    ax.plot([r["dose"] for r in bip], [r["x_fold"] for r in bip], color=OCHRE, lw=1.5,
            label=r"Partial shielding: target $x$ (bell)")
    ax.plot([r["dose"] for r in occ], [r["y_fold"] for r in occ], color=RED, lw=1.4, ls="--",
            label=r"Shielded inhibitor: substrate $y$")
    ax.plot([r["dose"] for r in pro], [r["x_fold"] for r in pro], color=BLUE, lw=1.6,
            label=r"Degrader / allosteric: target $x$")
    ax.plot([r["dose"] for r in pro], [r["y_fold"] for r in pro], color=BLUE, lw=1.3, ls=":",
            label=r"Degrader / allosteric: substrate $y$")
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e4)
    ax.set_ylim(0.0, 2.38)
    ax.set_xlabel("Perturbation dose (nM)")
    ax.set_ylabel("Steady-state fold change")
    ax.set_title("Phosphatase shielding vs. target depletion")
    ax.legend(frameon=False, loc="upper left", handlelength=1.8, labelspacing=0.24)

    # Panel b: Corollary 1b (Washout rebound)
    ax = fig.add_subplot(gs[0, 1])
    style_ax(ax, "b")
    tr = t1b["trajectory"]
    ts = [r["t"] for r in tr]
    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")
    ax.plot(ts, [r["y_occ_fold"] for r in tr], color=RED, lw=1.7,
            label=r"Inhibitor washout: substrate $y(t)$")
    ax.plot(ts, [r["x_occ_fold"] for r in tr], color=SLATE, lw=1.2, ls="--",
            label=r"Stored target pool $x(t)$ release")
    ax.plot(ts, [r["y_pro_fold"] for r in tr], color=BLUE, lw=1.6,
            label=r"Degrader washout: substrate $y(t)$")
    ax.set_xlim(0, 40)
    ax.set_ylim(0.0, 2.28)
    ax.set_xlabel("Time after drug washout (min)")
    ax.set_ylabel("Fold change relative to basal")
    ax.set_title("Washout rebound from shielded complex")
    ax.legend(frameon=False, loc="upper right", handlelength=1.8, labelspacing=0.26)

    # Panel c: Theorem 2 (Branched-hub sign inversion)
    ax = fig.add_subplot(gs[1, 0])
    style_ax(ax, "c")
    deg = t2["degrader"]
    inh = t2["inhibitor"]
    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")
    ax.plot([100 * r["suppression"] for r in deg], [r["y2_fold"] for r in deg],
            color=BLUE, lw=1.7, label=r"Degrader ($\Delta E_{1,T}<0$): collateral $y_2$")
    ax.plot([100 * r["suppression"] for r in deg], [r["x_fold"] for r in deg],
            color=BLUE, lw=1.3, ls="--", label=r"Degrader: upstream $x$")
    ax.plot([100 * r["suppression"] for r in inh], [r["y2_fold"] for r in inh],
            color=RED, lw=1.7, label=r"Ternary inhibitor ($\Delta I>0$): collateral $y_2$")
    ax.plot([100 * r["suppression"] for r in inh], [r["x_fold"] for r in inh],
            color=RED, lw=1.3, ls="--", label=r"Ternary inhibitor: upstream $x$")
    ax.set_xlim(0, 100)
    ax.set_ylim(0.0, 1.85)
    ax.set_xlabel(r"Primary target suppression, $1 - y_1/y_{1,0}$ (%)")
    ax.set_ylabel("Collateral or upstream fold change")
    ax.set_title("Branched-hub collateral sign inversion")
    ax.legend(frameon=False, loc="lower left", handlelength=1.8, labelspacing=0.24)

    # Panel d: Theorem 3A & 3B (Multisite and D-site docking bell curves)
    ax = fig.add_subplot(gs[1, 1])
    style_ax(ax, "d")
    c3 = [r for r in t3 if r["dose"] >= 0.3]
    doses3 = [r["dose"] for r in c3]
    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")
    ax.plot(doses3, [r["elk1p_dock_fold"] for r in c3], color=TEAL, lw=1.7,
            label="p-Elk1 (docking, Thm 3B)")
    ax.plot(doses3, [r["erkp_mono_fold"] for r in c3], color=PLUM, lw=1.6,
            label="Erkp (monophospho, Thm 3A)")
    ax.plot(doses3, [r["erkpp_fold"] for r in c3], color=SLATE, lw=1.3, ls="--",
            label="Erkpp (diphospho)")
    ax.set_xscale("log")
    ax.set_xlim(0.3, 1e4)
    ax.set_ylim(0.0, 7.2)
    ax.set_xlabel("Upstream kinase inhibitor concentration (nM)")
    ax.set_ylabel("Steady-state fold change")
    ax.set_title("Multisite and docking rational bell curves")
    ax.legend(frameon=False, loc="upper left", handlelength=1.6, labelspacing=0.24)

    save_both(fig, "Figure1_Theorems_Overview")


# =============================================================================
# FIGURE 2: Acute Phosphoproteomics & decryptM Validation (panels a-e)
# =============================================================================
def build_figure2():
    s2a_dir = os.path.join(ROOT, "analysis", "step2a_decryptm", "results")
    with open(os.path.join(s2a_dir, "step2a_summary_metrics.json")) as f:
        summary = json.load(f)
    with open(os.path.join(s2a_dir, "flagship_case_studies.json")) as f:
        flagship = json.load(f)

    fig = plt.figure(figsize=(9.8, 6.8))
    outer = gridspec.GridSpec(2, 1, figure=fig, hspace=0.44, height_ratios=[1.05, 1.0])
    top_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.34, width_ratios=[1.0, 1.05])
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.74, width_ratios=[0.90, 0.90, 1.20])

    # Panel a (top-left): PXD021836 ATP-competitive vs allosteric AKT
    ax = fig.add_subplot(top_gs[0, 0])
    style_ax(ax, "a", letter_xy=(-0.30, 1.05))
    markers_meta = summary["pxd021836_akt_modality_validation"]["markers"]
    row_order = [
        ("AKT2 pS458 (C-term tail)", "AKT2 pS458 (target)"),
        ("AKT1S1/PRAS40 pT246", "PRAS40 pT246"),
        ("FOXO3 pS253", "FOXO3 pS253"),
        ("CEP170 pS879", "CEP170 pS879"),
        ("GSK3B pS9", "GSK3B pS9"),
        ("RPS6KB1/p70S6K pS389", "RPS6KB1 pS389"),
        ("MAPK3/ERK1 pT202", "ERK1 pT202"),
    ]
    ax.axvline(0.0, color=SLATE, lw=0.8, ls="--")
    y_positions = np.arange(len(row_order))[::-1]
    for idx_r, (m_key, lbl) in enumerate(row_order):
        yv = y_positions[idx_r]
        mdata = markers_meta[m_key]
        for off, ch_name, col, mk, lab in [
            (+0.15, "AZD5363 (ATP-comp.)", RED, "o", "AZD5363 (ATP-site)"),
            (-0.15, "MK-2206 (Allosteric)", BLUE, "s", "MK-2206 (allosteric)"),
        ]:
            ch = mdata["channels"][ch_name]
            mean_l2 = ch["mean_log2_fc"]
            ci_lo, ci_hi = ch["ci95_log2"]
            reps = [math.log2(r) for r in ch["rep_linear_ratios"]]
            ax.scatter(reps, [yv + off] * len(reps), facecolors="none", edgecolors=col,
                       s=14, linewidths=0.7, alpha=0.65, zorder=3)
            ax.errorbar(
                mean_l2, yv + off,
                xerr=[[mean_l2 - ci_lo], [ci_hi - mean_l2]],
                fmt=mk, color=col, markersize=4.4, elinewidth=1.1, capsize=2.0,
                label=lab if idx_r == 0 else None, zorder=4,
            )
    ax.set_yticks(y_positions)
    ax.set_yticklabels([r[1] for r in row_order])
    ax.set_xlim(-3.1, 1.45)
    ax.set_xlabel(r"$\log_2$ fold change vs. DMSO ($n=4$ MS3 replicates)")
    ax.set_title("ATP-site vs. allosteric AKT inhibition (BT-474)")
    ax.legend(frameon=False, loc=(0.64, 0.36), handletextpad=0.30, fontsize=7.2)

    # Panel b (top-right): K562 + Imatinib MAPK wave
    ax = fig.add_subplot(top_gs[0, 1])
    style_ax(ax, "b", letter_xy=(-0.15, 1.05))
    ima_targets = [
        ("MAP2K1", "MANS(ph)FVGTR", "MEK1/2 pS218/S222", OCHRE),
        ("MAPK1", "HTGFLT(ph)EYVATR", "ERK2 pT185", RED),
        ("MAPK1", "HTGFLTEY(ph)VATR", "ERK2 pY187", BLUE),
        ("MAPK3", "HTGFLTEY(ph)VATR", "ERK1 pY204", TEAL),
    ]
    def map_x_ima(d):
        return -2.2 if d <= 0 else math.log10(d)

    dense_d = [0.0] + list(np.logspace(-1.6, 4.0, 120))
    dense_x = [map_x_ima(d) for d in dense_d]
    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")

    for g_sub, seq_sub, lbl, col in ima_targets:
        for obj in flagship.values():
            if (obj["experiment"] == "ddPTM_K562_Imatinib_30min_R1"
                    and g_sub in obj["gene"]
                    and seq_sub in obj["mod_seq"]
                    and obj["mod_seq"].count("(ph)") == 1):
                yh2 = [2.0 ** z for z in predict_m2(tuple(obj["m2_params"]), tuple(dense_d))]
                ax.plot(dense_x, yh2, color=col, lw=1.5, label=lbl)
                obs_x = [map_x_ima(d) for d in obj["doses"]]
                ax.scatter(obs_x, obj["obs_linear"], color=col, s=15, zorder=4)
                if lbl == "ERK2 pT185":
                    yh1 = [2.0 ** z for z in predict_m1(tuple(obj["m1_params"]), tuple(dense_d))]
                    ax.plot(dense_x, yh1, color=SLATE, lw=1.2, ls="--", label="4PL Hill fit (ERK2)")
                break

    tick_d = [0.0, 0.03, 0.3, 3.0, 30.0, 300.0, 10000.0]
    tick_lbl = ["0", "0.03", "0.3", "3", "30", "300", "10k"]
    ax.set_xticks([map_x_ima(d) for d in tick_d])
    ax.set_xticklabels(tick_lbl)
    ax.set_ylim(0.0, 2.15)
    ax.set_xlabel("Imatinib concentration (nM, 30 min SPS-MS3)")
    ax.set_ylabel("Phosphorylation relative to DMSO")
    ax.set_title("Low-dose MAPK activation wave (K562)")
    ax.legend(frameon=False, loc="upper right", handlelength=1.5, labelspacing=0.22, fontsize=7.3)

    # Panel c (bottom-left): A431 + Dasatinib SRC pY419 -> EGFR pY869
    ax = fig.add_subplot(bot_gs[0, 0])
    style_ax(ax, "c", letter_xy=(-0.22, 1.05))
    src_reps, egfr_reps = [], []
    for k_id, obj in sorted(flagship.items()):
        if "3_EGFR_Inhibitors_Curves" in obj["exp_uid"] and "A431_Dasatinib_30min_R" in obj["experiment"]:
            if obj["mod_seq"] == "LIEDNEY(ph)TAR":
                src_reps.append(obj)
            elif obj["mod_seq"] == "LLGAEEKEY(ph)HAEGGK":
                egfr_reps.append(obj)

    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")
    for reps, col, lbl in [(src_reps, RED, "SRC pY419"), (egfr_reps, BLUE, "EGFR pY869")]:
        d_ref = reps[0]["doses"]
        xs = [map_x_ima(d) for d in d_ref]
        for r in reps:
            if len(r["obs_linear"]) == len(d_ref):
                ax.plot(xs, r["obs_linear"], color=col, lw=0.7, alpha=0.28)
        means = [np.mean([r["obs_linear"][i] for r in reps if len(r["obs_linear"]) == len(d_ref)])
                 for i in range(len(d_ref))]
        ax.plot(xs, means, color=col, lw=1.6, marker="o", markersize=3.5, label=f"{lbl} (n={len(reps)})")

    ax.set_xticks([map_x_ima(d) for d in [0.0, 0.3, 3.0, 30.0, 300.0, 10000.0]])
    ax.set_xticklabels(["0", "0.3", "3", "30", "300", "10k"])
    ax.set_ylim(0.0, 2.65)
    ax.set_xlabel("Dasatinib (nM, A431)")
    ax.set_ylabel("Relative phosphorylation")
    ax.set_title("SRC unlatching to EGFR")
    ax.legend(frameon=False, loc="upper right", handlelength=1.3, fontsize=7.2)

    # Panel d (bottom-middle): BT-474 + Lapatinib ERBB2 same tail peptide
    ax = fig.add_subplot(bot_gs[0, 1])
    style_ax(ax, "d", letter_xy=(-0.20, 1.05))
    her2_t, her2_y = None, None
    for obj in flagship.values():
        if obj["experiment"] == "ddPTM_BT-474_Lapatinib_2h_R1":
            if obj["mod_seq"] == "GT(ph)PTAENPEYLGLDVPV":
                her2_t = obj
            elif obj["mod_seq"] == "GTPTAENPEY(ph)LGLDVPV":
                her2_y = obj

    def map_x_lap(d):
        return -0.5 if d <= 0 else math.log10(d)

    dense_lap = [0.0] + list(np.logspace(0.0, 4.0, 100))
    ax.axhline(1.0, color=LIGHT_GREY, lw=0.8, ls=":")
    for obj, col, lbl in [(her2_t, PLUM, "ERBB2 pT1240"), (her2_y, TEAL, "ERBB2 pY1248")]:
        yh = [2.0 ** z for z in predict_m2(tuple(obj["m2_params"]), tuple(dense_lap))]
        ax.plot([map_x_lap(d) for d in dense_lap], yh, color=col, lw=1.6, label=lbl)
        ax.scatter([map_x_lap(d) for d in obj["doses"]], obj["obs_linear"], color=col, s=15, zorder=4)

    ax.set_xticks([map_x_lap(d) for d in [0.0, 3.0, 30.0, 300.0, 10000.0]])
    ax.set_xticklabels(["0", "3", "30", "300", "10k"])
    ax.set_ylim(0.0, 3.45)
    ax.set_xlabel("Lapatinib (nM, BT-474)")
    ax.set_ylabel("Relative phosphorylation")
    ax.set_title("ERBB2 tail divergence")
    ax.legend(frameon=False, loc="upper left", handlelength=1.3, fontsize=7.2)

    # Panel e (bottom-right): Enrichment & concordance forest plot
    ax = fig.add_subplot(bot_gs[0, 2])
    style_ax(ax, "e", letter_xy=(-0.44, 1.05))
    enr = summary["structural_enrichments_theorems_3a_3b"]
    rec_a431 = summary["out_of_sample_generalization"]["a431_quadruplicate_recurrence"]
    rec_ms3 = summary["out_of_sample_generalization"]["k562_dasatinib_ms2_vs_ms3_concordance"]
    f_rows = [
        ("MS2 vs. MS3", rec_ms3["odds_ratio"], rec_ms3["ci95"], BLUE),
        ("A431 replicates", rec_a431["odds_ratio"], rec_a431["ci95"], TEAL),
        ("S1 bell | S2 down (0 MC)", enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down_ZeroMissedCleavage"]["odds_ratio"],
         enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down_ZeroMissedCleavage"]["ci95"], RED),
        ("S1 bell | S2 down (all)", enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down"]["odds_ratio"],
         enr["Theorem3A_S1_Bell_Given_Sibling_S2_Down"]["ci95"], OCHRE),
        ("Signaling hubs", enr["Theorem3B_SignalingHubs_StringentBell_vs_AllPhospho"]["odds_ratio"],
         enr["Theorem3B_SignalingHubs_StringentBell_vs_AllPhospho"]["ci95"], PLUM),
        ("Phospho >=2 (all)", 0.98, [0.91, 1.05], SLATE),
    ]
    ypos = np.arange(len(f_rows))[::-1]
    ax.axvline(1.0, color=SLATE, lw=0.8, ls="--")
    for idx_f, (flbl, or_v, ci, col) in enumerate(f_rows):
        yv = ypos[idx_f]
        ax.errorbar(
            or_v, yv, xerr=[[or_v - ci[0]], [ci[1] - or_v]],
            fmt="o", color=col, markersize=4.4, elinewidth=1.2, capsize=2.0
        )
    ax.set_xscale("log")
    ax.set_xlim(0.7, 20.0)
    ax.set_xticks([1, 2, 5, 10])
    ax.set_xticklabels(["1", "2", "5", "10"])
    ax.set_yticks(ypos)
    ax.set_yticklabels([r[0] for r in f_rows], fontsize=7.6)
    ax.set_xlabel("Odds ratio (95% CI)")
    ax.set_title("Replication and motif enrichment")

    save_both(fig, "Figure2_decryptM_Validation")


# =============================================================================
# FIGURE 3: Paired PROTAC / Inhibitor / Mutant Multi-Omics (panels a-e)
# =============================================================================
def build_figure3():
    s2b_path = os.path.join(ROOT, "analysis", "step2b_protac", "results", "step2b_summary_metrics.json")
    with open(s2b_path) as f:
        m = json.load(f)

    s1 = m["system1_akt_iny05040_vs_gdc0068"]
    s2 = m["system2_btk_wt_t474i_l528w_pirtobrutinib"]
    s3 = m["system3_cdk6_bsj03123_palbociclib_pom"]

    fig = plt.figure(figsize=(9.8, 6.9))
    outer = gridspec.GridSpec(2, 1, figure=fig, hspace=0.46, height_ratios=[1.0, 1.08])
    top_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.48)
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.58)

    # Panel a (top-left): MOLT4 4 h target degradation vs CRBN neo-substrates
    ax = fig.add_subplot(top_gs[0, 0])
    style_ax(ax, "a", letter_xy=(-0.28, 1.05))
    akt_genes = ["AKT1", "AKT2", "AKT3", "PDPK1", "MTOR", "IKZF1", "IKZF3", "ZFP91", "GSPT1"]
    vals = [s1["molt4_key_targets"][g]["log2FC"] for g in akt_genes]
    cols = [BLUE if g.startswith("AKT") else SLATE for g in akt_genes]
    ypos = np.arange(len(akt_genes))[::-1]
    ax.axvline(0.0, color=SLATE, lw=0.8, ls="--")
    ax.barh(ypos, vals, height=0.58, color=cols, alpha=0.88)
    ax.set_yticks(ypos)
    ax.set_yticklabels(akt_genes)
    ax.set_xlim(-4.4, 0.8)
    ax.set_xlabel(r"Protein $\log_2$FC (INY-05-040, 4 h)")
    ax.set_title("MOLT4 target specificity")

    # Panel b (top-middle): 10 h differential t-statistics (INY-05-040 vs GDC-0068)
    ax = fig.add_subplot(top_gs[0, 1])
    style_ax(ax, "b", letter_xy=(-0.32, 1.05))
    exp_map = {x["symbol"]: x for x in s1["experimental_multiomics_10h_24h"]["flagship_experimental_contrasts"]}
    t_rows = [
        ("IRS2", "IRS2"), ("ERBB3", "ERBB3"), ("AHR", "AHR (TF)"),
        ("MSMO1", "MSMO1"), ("INSIG1", "INSIG1"), ("LDLR", "LDLR"),
        ("SQLE", "SQLE"), ("SREBF1", "SREBF1 (TF)"), ("SREBF2", "SREBF2 (TF)"),
    ]
    ypos = np.arange(len(t_rows))[::-1]
    ax.axvline(0.0, color=SLATE, lw=0.8, ls="--")
    ax.axhline(ypos[2] - 0.5, color=LIGHT_GREY, lw=0.8, ls=":")
    for idx, (sym, disp) in enumerate(t_rows):
        yv = ypos[idx]
        td = exp_map[sym]["t_degrader_10h"]
        ti = exp_map[sym]["t_gdc0068_10h"]
        ax.plot([ti, td], [yv, yv], color=LIGHT_GREY, lw=1.3, zorder=2)
        ax.scatter(ti, yv, marker="s", s=23, color=RED, zorder=3,
                   label="GDC-0068" if idx == 0 else None)
        ax.scatter(td, yv, marker="o", s=25, color=BLUE, zorder=4,
                   label="INY-05-040" if idx == 0 else None)
    ax.set_yticks(ypos)
    ax.set_yticklabels([r[1] for r in t_rows])
    ax.set_xlim(-5.8, 16.0)
    ax.set_xlabel("Differential t-statistic (10 h vs. DMSO)")
    ax.set_title("Sterol regulon sign inversion")
    ax.legend(frameon=False, loc="lower right", handletextpad=0.3, fontsize=7.3)

    # Panel c (top-right): COSMOS hop-distance decay & GDC-0068 graph CV
    ax = fig.add_subplot(top_gs[0, 2])
    style_ax(ax, "c", letter_xy=(-0.24, 1.05))
    hops = s1["theorem4_hop_polarity_decay"]
    xs = np.arange(len(hops))
    ax.axhline(0.50, color=SLATE, lw=0.8, ls="--", label="Chance (0.50)")
    ax.plot(xs, [h["inh_sign_acc"] for h in hops], color=RED, marker="s", markersize=4.4,
            lw=1.5, label="GDC-0068 (inhibitor)")
    ax.plot(xs, [h["deg_sign_acc"] for h in hops], color=BLUE, marker="o", markersize=4.4,
            lw=1.5, label="INY-05-040 (degrader)")
    cv = s1["leak_free_cv_5fold_50rep_gdc0068_graph"]
    ax.axhline(cv["model2_signed_stoichiometric_prop_acc"], color=TEAL, lw=1.1, ls="-.",
               label=f"GDC-graph CV ({cv['model2_signed_stoichiometric_prop_acc']:.2f})")
    ax.set_xticks(xs)
    ax.set_xticklabels(["1", "2", "3", "4", r"$\geq 5$"])
    ax.set_ylim(0.42, 1.04)
    ax.set_xlabel("Directed path distance d from AKT1/2")
    ax.set_ylabel("M-matrix sign accuracy")
    ax.set_title("Tree polarity decay across hops")
    ax.legend(frameon=False, loc="upper right", fontsize=7.0, handlelength=1.5, labelspacing=0.20)

    # Panel d (bottom-left): BTK-WT / T474I / L528W phosphotyrosine proteomics
    ax = fig.add_subplot(bot_gs[0, 0])
    style_ax(ax, "d", letter_xy=(-0.28, 1.05))
    fb = {(row["gene"], row["site"]): row for row in s2["flagship_bcr_sites"]}
    btk_rows = [
        ("BTK pY223", -1.088, -0.178, -1.457),
        ("BTK pY551", fb[("BTK", "Y551")]["fc_wt_pirto"], fb[("BTK", "Y551")]["fc_t474i_pirto"], fb[("BTK", "Y551")]["fc_l528w_basal"]),
        ("BTK pY334", fb[("BTK", "Y334")]["fc_wt_pirto"], fb[("BTK", "Y334")]["fc_t474i_pirto"], fb[("BTK", "Y334")]["fc_l528w_basal"]),
        ("PLCG2 pY753", fb[("PLCG2", "Y753")]["fc_wt_pirto"], fb[("PLCG2", "Y753")]["fc_t474i_pirto"], fb[("PLCG2", "Y753")]["fc_l528w_basal"]),
        ("SYK pY629", fb[("SYK", "Y629")]["fc_wt_pirto"], fb[("SYK", "Y629")]["fc_t474i_pirto"], fb[("SYK", "Y629")]["fc_l528w_basal"]),
        ("ERK1 pY204", fb[("MAPK3", "Y204")]["fc_wt_pirto"], fb[("MAPK3", "Y204")]["fc_t474i_pirto"], fb[("MAPK3", "Y204")]["fc_l528w_basal"]),
        ("ERK2 pT185", fb[("MAPK1", "T185")]["fc_wt_pirto"], fb[("MAPK1", "T185")]["fc_t474i_pirto"], fb[("MAPK1", "T185")]["fc_l528w_basal"]),
        ("SHP-2 pY580", fb[("PTPN11", "Y580")]["fc_wt_pirto"], fb[("PTPN11", "Y580")]["fc_t474i_pirto"], fb[("PTPN11", "Y580")]["fc_l528w_basal"]),
        ("SHP-1 pY541", fb[("PTPN6", "Y541")]["fc_wt_pirto"], fb[("PTPN6", "Y541")]["fc_t474i_pirto"], fb[("PTPN6", "Y541")]["fc_l528w_basal"]),
        ("SHIP-1 pY865", fb[("INPP5D", "Y865")]["fc_wt_pirto"], fb[("INPP5D", "Y865")]["fc_t474i_pirto"], fb[("INPP5D", "Y865")]["fc_l528w_basal"]),
    ]
    ypos = np.arange(len(btk_rows))[::-1]
    ax.axvline(0.0, color=SLATE, lw=0.8, ls="--")
    for idx, (lbl, wt_v, t4_v, lw_v) in enumerate(btk_rows):
        yv = ypos[idx]
        ax.plot([0.0, wt_v], [yv, yv], color=LIGHT_GREY, lw=1.0, zorder=1)
        ax.scatter(wt_v, yv, marker="o", s=23, color=RED, zorder=4,
                   label="BTK-WT + pirto" if idx == 0 else None)
        ax.scatter(t4_v, yv, marker="s", s=21, color=TEAL, zorder=3,
                   label="BTK-T474I + pirto" if idx == 0 else None)
        ax.scatter(lw_v, yv, marker="D", s=19, color=PLUM, zorder=3,
                   label="BTK-L528W basal" if idx == 0 else None)
    ax.set_yticks(ypos)
    ax.set_yticklabels([r[0] for r in btk_rows])
    ax.set_xlim(-2.25, 2.85)
    ax.set_xlabel(r"Phosphotyrosine $\log_2$FC (PXD039012)")
    ax.set_title("BTK scaffolding and gatekeeper rescue")
    ax.legend(frameon=False, loc="lower left", fontsize=7.2, handletextpad=0.25)

    # Panel e (bottom-right): MM1.S CDK6 target inversion vs 24 h convergence
    ax = fig.add_subplot(bot_gs[0, 1])
    style_ax(ax, "e", letter_xy=(-0.34, 1.05))
    kp = s3["key_global_proteins"]
    psp_map = {x["id"]: x for x in s3["psp_cdk6_primary_substrates"]["sites"]}
    ols_map = {x["id"]: x for x in s3["scale_calibrated_stoichiometric_discordance_24h"]["sites"]}
    cdk_rows = [
        ("CDK6 protein (24 h)", kp["CDK6"]["Palb_24h"], kp["CDK6"]["BSJ_24h"]),
        ("CDK4 protein (3 h)", kp["CDK4"]["Palb_3h"], kp["CDK4"]["BSJ_3h"]),
        ("CDK4 protein (24 h)", kp["CDK4"]["Palb_24h"], kp["CDK4"]["BSJ_24h"]),
        ("RBL2 pT401 (3 h)", psp_map["RBL2.401.T.1"]["Palb_3h"], psp_map["RBL2.401.T.1"]["BSJ_3h"]),
        ("RB1 pS795 (3 h)", psp_map["RB1.795.S.2"]["Palb_3h"], psp_map["RB1.795.S.2"]["BSJ_3h"]),
        ("FOXM1 pT612 (24 h)", psp_map["FOXM1.612.T.1"]["Palb_24h"], psp_map["FOXM1.612.T.1"]["BSJ_24h"]),
        ("GTPBP2 pS82 (24 h)", ols_map["GTPBP2.82.S.1"]["ols_resid_Palb_24h"], ols_map["GTPBP2.82.S.1"]["ols_resid_BSJ_24h"]),
        ("NEDD1 pS404 (24 h)", ols_map["NEDD1.404.S.1"]["ols_resid_Palb_24h"], ols_map["NEDD1.404.S.1"]["ols_resid_BSJ_24h"]),
        ("GTSE1 pS439 (24 h)", ols_map["GTSE1.439.S.1"]["ols_resid_Palb_24h"], ols_map["GTSE1.439.S.1"]["ols_resid_BSJ_24h"]),
    ]
    ypos = np.arange(len(cdk_rows))[::-1]
    ax.axvline(0.0, color=SLATE, lw=0.8, ls="--")
    ax.axhline(ypos[2] - 0.5, color=LIGHT_GREY, lw=0.8, ls=":")
    ax.axhline(ypos[5] - 0.5, color=LIGHT_GREY, lw=0.8, ls=":")
    for idx, (lbl, vp, vb) in enumerate(cdk_rows):
        yv = ypos[idx]
        ax.plot([vp, vb], [yv, yv], color=LIGHT_GREY, lw=1.2, zorder=2)
        ax.scatter(vp, yv, marker="s", s=23, color=RED, zorder=3,
                   label="Palbociclib" if idx == 0 else None)
        ax.scatter(vb, yv, marker="o", s=25, color=BLUE, zorder=4,
                   label="BSJ-03-123 (PROTAC)" if idx == 0 else None)
    ax.set_yticks(ypos)
    ax.set_yticklabels([r[0] for r in cdk_rows], fontsize=7.6)
    ax.set_xlim(-13.8, 5.2)
    ax.set_xlabel("Protein Z-score or OLS-calibrated phospho Z")
    ax.set_title("MM1.S CDK6 target vs. substrate response")
    ax.legend(frameon=False, loc="lower left", fontsize=7.2, handletextpad=0.3)

    save_both(fig, "Figure3_PROTAC_Inhibitor_Discordance")


# =============================================================================
# FIGURE 4: Pan-Cancer Viability, Dual-MS Biomarkers & Kinome Atlas (panels a-f)
# =============================================================================
def build_figure4():
    s2c_dir = os.path.join(ROOT, "analysis", "step2c_depmap", "results")
    with open(os.path.join(s2c_dir, "step2c_summary_metrics.json")) as f:
        m = json.load(f)

    kinome_rows = []
    with open(os.path.join(s2c_dir, "pankinome_285drug_crispr_concordance.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["spearman_r_best_target"] = float(row["spearman_r_best_target"])
            kinome_rows.append(row)
    kinome_rows.sort(key=lambda r: r["spearman_r_best_target"], reverse=True)

    p1 = m["pillar1_akt_pancancer_modality_screen"]
    p2 = m["pillar2_pankinome_drug_crispr_atlas"]
    p3 = m["pillar3_modality_class_contrasts"]
    rw = p1["raw_well_302_panel"]

    fig = plt.figure(figsize=(10.0, 7.2))
    outer = gridspec.GridSpec(2, 1, figure=fig, hspace=0.46, height_ratios=[1.0, 1.05])
    top_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.38)
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.58, width_ratios=[1.02, 1.02, 0.96])

    # Panel a: 9-dose Day-0 Growth Inhibition curves across 302 cell lines
    ax = fig.add_subplot(top_gs[0, 0])
    style_ax(ax, "a")
    ax.axhline(0.5, color=LIGHT_GREY, lw=0.8, ls=":")
    ax.axhline(1.0, color=SLATE, lw=0.9, ls="--")
    xs = np.arange(9)
    for d_key, lbl, col in [
        ("Ipatasertib", "Ipatasertib (catalytic)", BLUE),
        ("INY-03-041", "INY-03-041 (PROTAC)", OCHRE),
        ("INY-050-040", "INY-05-040 (PROTAC)", RED),
    ]:
        prof = rw["per_drug"][d_key]["dose_profile"]
        ys = [p["mean_GI"] for p in prof]
        ax.plot(xs[:8], ys[:8], color=col, lw=1.6, marker="o", markersize=3.6, label=lbl)
        ax.plot(xs[7:], ys[7:], color=col, lw=1.2, ls="--", alpha=0.7)
        ax.scatter([xs[8]], [ys[8]], facecolors="white", edgecolors=col, s=22, linewidths=1.2, zorder=5)

    ax.text(0.2, 1.05, "Cytostasis (GI = 1.0)", fontsize=7.2, color=SLATE)
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_xticklabels(["1.5n", "14n", "123n", "1.1u", "10u"])
    ax.set_ylim(-0.05, 2.02)
    ax.set_xlabel("Concentration (M, 144 h, N = 302)")
    ax.set_ylabel("Mean Day-0 normalized GI")
    ax.set_title("Pan-cancer AKT dose trajectories")
    ax.legend(frameon=False, loc="upper left", fontsize=7.1, handlelength=1.5)

    # Panel b: Net cytotoxicity (% GI > 1.0) at 370 nM, 1.11 uM, 3.33 uM
    ax = fig.add_subplot(top_gs[0, 1])
    style_ax(ax, "b")
    dose_idxs = [5, 6, 7]
    x_grp = np.arange(3)
    w = 0.24
    for k_i, (d_key, lbl, col) in enumerate([
        ("Ipatasertib", "Ipatasertib", BLUE),
        ("INY-03-041", "INY-03-041", OCHRE),
        ("INY-050-040", "INY-05-040", RED),
    ]):
        pcts = [rw["per_drug"][d_key]["dose_profile"][di]["pct_cytotoxic_GI_gt_1"] for di in dose_idxs]
        ax.bar(x_grp + (k_i - 1) * w, pcts, width=w, color=col, alpha=0.9, label=lbl)
    ax.set_xticks(x_grp)
    ax.set_xticklabels(["370 nM", r"1.11 $\mu$M", r"3.33 $\mu$M"])
    ax.set_ylim(0, 55)
    ax.set_xlabel("Selective concentration window")
    ax.set_ylabel("Net cytotoxic lines, GI > 1 (%)")
    ax.set_title("Conversion from cytostasis to death")
    ax.legend(frameon=False, loc="upper left", fontsize=7.2)

    # Panel c: Nested 5-fold CV progression (OOS Pearson r with 95% CI)
    ax = fig.add_subplot(top_gs[0, 2])
    style_ax(ax, "c")
    cv_block = p1["leak_free_nested_cv_prediction"]
    cv_models = [
        ("M0\nGenotype", cv_block["model0_clinical_lineage_dt_genotype"], SLATE),
        ("M1\n+ABCB1", cv_block["model1_plus_abcb1_and_e3_ligase"], OCHRE),
        ("M2A\n+Pathway", cv_block["model2a_pre_step2c_canonical_pathway"], TEAL),
        ("M2B\n+Omics", cv_block["model2b_inside_fold_multiomic_signaling"], RED),
    ]
    xm = np.arange(len(cv_models))
    for i, (mlbl, mobj, col) in enumerate(cv_models):
        rv = mobj["oos_pearson_r"]
        lo, hi = mobj["oos_pearson_r_ci95"]
        ax.bar(i, rv, width=0.52, color=col, alpha=0.86)
        ax.errorbar(i, rv, yerr=[[rv - lo], [hi - rv]], fmt="none", ecolor=DARK, elinewidth=1.1, capsize=2.8)
    ax.set_xticks(xm)
    ax.set_xticklabels([c[0] for c in cv_models], fontsize=7.4)
    ax.set_ylim(0.0, 0.68)
    ax.set_ylabel("Out-of-sample Pearson r (N = 280)")
    ax.set_title("Nested 5-fold cross-validation")

    # Panel d: Confounders, RPPA & Dual-MS replicated biomarkers
    ax = fig.add_subplot(bot_gs[0, 0])
    style_ax(ax, "d", letter_xy=(-0.44, 1.05))
    cov = p1["confounder_and_covariate_audit"]
    rppa_map = {x["antibody"]: x for x in p1["rppa_phosphoproteomic_biomarkers"]["top_20_antibodies"]}
    dms = p1["dual_ms_proteomics_replication"]["flagship_mechanistic_proteins"]
    bio_rows = [
        ("Doubling time", cov["doubling_time_h"]["spearman_r_delta_GI_le1_11uM"], None, SLATE),
        ("CRBN mRNA", cov["CRBN"]["spearman_r_delta_GI_le1_11uM"], None, SLATE),
        ("ABCB1 mRNA", cov["ABCB1"]["spearman_r_delta_GI_le1_11uM"], None, OCHRE),
        ("Akt pT308 (RPPA)", rppa_map["Akt_pT308"]["spearman_r_le1_11uM_orth"], None, TEAL),
        ("TSC2 pT1462 (RPPA)", rppa_map["Tuberin_pT1462"]["spearman_r_le1_11uM_orth"], None, TEAL),
        ("Bim (RPPA)", rppa_map["Bim(CST2933)"]["spearman_r_le1_11uM_orth"], None, TEAL),
        ("ENSA (dual MS)", dms["ENSA"]["procan_r_le1uM"], dms["ENSA"]["ccle_tmt_r_le1uM"], RED),
        ("LSS (dual MS)", dms["LSS"]["procan_r_le1uM"], dms["LSS"]["ccle_tmt_r_le1uM"], RED),
        ("PARP1 (dual MS)", dms["PARP1"]["procan_r_le1uM"], dms["PARP1"]["ccle_tmt_r_le1uM"], RED),
        ("ANXA1 (dual MS)", dms["ANXA1"]["procan_r_le1uM"], dms["ANXA1"]["ccle_tmt_r_le1uM"], BLUE),
    ]
    ypos = np.arange(len(bio_rows))[::-1]
    ax.axvline(0.0, color=SLATE, lw=0.8, ls="--")
    for i, (blbl, r1, r2, col) in enumerate(bio_rows):
        yv = ypos[i]
        if r2 is None:
            ax.barh(yv, r1, height=0.55, color=col, alpha=0.88)
        else:
            ax.barh(yv + 0.14, r1, height=0.26, color=col, alpha=0.92)
            ax.barh(yv - 0.14, r2, height=0.26, color=col, alpha=0.55)
    ax.set_yticks(ypos)
    ax.set_yticklabels([r[0] for r in bio_rows], fontsize=7.4)
    ax.set_xlim(-0.52, 0.40)
    ax.set_xlabel("Spearman r with PROTAC gain")
    ax.set_title("Replicated multi-omic predictors")

    # Panel e: Ranked waterfall of 285 pure kinase inhibitors in PRISM x Chronos
    ax = fig.add_subplot(bot_gs[0, 1])
    style_ax(ax, "e", letter_xy=(-0.22, 1.05))
    cls_col = {
        "SingleAxis_Catalytic_RTK_Lipid": TEAL,
        "MultiDomain_Scaffold_Hub": RED,
        "CellCycle_MAPK_SerThr_Other": LIGHT_GREY,
    }
    med_r = p2["median_spearman_r_best_target"]
    ax.axhline(0.0, color=SLATE, lw=0.8)
    ax.axhline(med_r, color=PLUM, lw=0.9, ls="--", label=f"Median r = {med_r:+.3f}")
    for idx, r in enumerate(kinome_rows):
        c = cls_col.get(r["kinase_structural_class"], LIGHT_GREY)
        ax.vlines(idx, 0.0, r["spearman_r_best_target"], color=c, lw=0.9)
    ax.plot([], [], color=TEAL, lw=2.0, label="Single-axis RTK / lipid")
    ax.plot([], [], color=RED, lw=2.0, label="Multi-domain scaffold")
    ax.set_xlim(-4, len(kinome_rows) + 4)
    ax.set_ylim(-0.22, 0.54)
    ax.set_xlabel("285 kinase inhibitors (ranked)")
    ax.set_ylabel("Spearman r (PRISM vs. CRISPR)")
    ax.set_title("Kinome drug-CRISPR concordance")
    ax.legend(frameon=False, loc="upper right", fontsize=6.9, handlelength=1.4, labelspacing=0.20)

    # Panel f: RAF monomer vs dimer transactivation
    ax = fig.add_subplot(bot_gs[0, 2])
    style_ax(ax, "f", letter_xy=(-0.38, 1.05))
    raf = p3["raf_monomer_vs_dimer_paradox"]
    raf_items = [
        ("Dabrafenib", raf["dabrafenib"]),
        ("Vemurafenib", raf["vemurafenib"]),
        ("Encorafenib", raf["lgx818"]),
        ("AZ-628", raf["az-628"]),
        ("TAK-632", raf["tak-632"]),
    ]
    ypos = np.arange(len(raf_items))[::-1]
    ax.axvline(1.0, color=SLATE, lw=0.8, ls="--")
    for idx, (rlbl, robj) in enumerate(raf_items):
        yv = ypos[idx]
        b_auc = robj["braf_mut_mean_auc"]
        r_auc = robj["ras_mut_mean_auc"]
        ax.plot([b_auc, r_auc], [yv, yv], color=LIGHT_GREY, lw=1.3, zorder=2)
        ax.scatter(b_auc, yv, marker="o", s=24, color=BLUE, zorder=3,
                   label="BRAF-mutant" if idx == 0 else None)
        ax.scatter(r_auc, yv, marker="s", s=24, color=RED if r_auc > 1.0 else TEAL, zorder=4,
                   label="RAS-mutant" if idx == 0 else None)
    ax.set_yticks(ypos)
    ax.set_yticklabels([r[0] for r in raf_items], fontsize=7.6)
    ax.set_xlim(0.62, 1.22)
    ax.set_xlabel("Mean PRISM viability AUC")
    ax.set_title("RAF monomer vs. dimer")
    ax.legend(frameon=False, loc="lower right", fontsize=7.1, handletextpad=0.25)

    save_both(fig, "Figure4_PanCancer_DepMap_Validation")


if __name__ == "__main__":
    build_figure1()
    build_figure2()
    build_figure3()
    build_figure4()
