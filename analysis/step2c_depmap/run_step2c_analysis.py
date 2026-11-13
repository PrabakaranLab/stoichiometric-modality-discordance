#!/usr/bin/env python3
"""
Step 2C Empirical Validation Pipeline (Peer-Reviewer Hardened):
Pan-Cancer Cell-Line Modality Discordance, On-Target Degrader Cytotoxicity, and
Kinome-Wide Drug-CRISPR Non-Equivalence Across DepMap, PRISM & Dual MS Proteomics
(Theorems 1, 2, 2b, 3 & 4).

Datasets analyzed (100% offline local sanctioned public repositories; zero wet-lab experiments):
1. AstraZeneca / Horizon Pan-Cancer Head-to-Head AKT Modality Screen (OSF us45v; Erickson et al., Nature 2024):
   - 302 pan-cancer cell lines (288 AZ QC-passed curve summary + 25,254 raw Day-0-normalized GI wells across
     9 concentrations [1.52 nM to 10 uM], 144 h) comparing ATP-competitive catalytic Ipatasertib (GDC-0068)
     head-to-head against pan-AKT CRBN degraders INY-05-040 (2nd-gen) and INY-03-041 (1st-gen), plus cell-line
     doubling times (R20320_Cell_Line_Panel.xlsx).
2. Broad Institute DepMap 24Q2 Public (Figshare+ 25880521, DOI: 10.25452/figshare.plus.25880521.v1):
   - Chronos genome-wide CRISPR-Cas9 knockout gene effects (1,150 lines x 18,443 genes), RNA-seq log2(TPM+1)
     (1,517 lines x 19,193 genes), and Hotspot + Damaging somatic mutation matrices.
3. Broad PRISM Repurposing 20Q2 Secondary & Primary Screens (Figshare 20564034, DOI: 10.6084/m9.figshare.20564034.v1):
   - 8-point dose-response viability AUC/IC50 parameters (1,489 compounds) + Primary log2FC (5,102 compounds).
4. Three Orthogonal Pan-Cancer Proteomics & Phosphoproteomics Cohorts:
   - CCLE RPPA Phosphoproteomics (EH3083 / Ghandi et al., Nature 2019: 898 DepMap lines x 214 antibodies).
   - Sanger Cell Model Passports ProCan-DepMapSanger DIA-MS Proteomics (Goncalves et al., Cancer Cell 2022:
     948 mapped DepMap lines x 8,457 proteins).
   - Broad CCLE TMT10-MS3 Quantitative Proteomics (EH3459 / Nusinow et al., Cell 2020: 375 DepMap lines x 12,196 genes).

Methodological & ML Safeguards:
- Explicitly detects, quantifies, and excludes the 10 uM (Dose #9) non-specific amphiphilic PROTAC toxicity spike
  from Raw_data_GI_normalisation.xlsx, grounding all primary efficacy, cytotoxicity, and biomarker analyses in
  selective nanomolar / low-micromolar windows (<= 1.11 uM [Doses 1-7] and <= 3.33 uM [Doses 1-8]).
- Audits doubling time and E3 ligase complex subunits (CRBN, DDB1, CUL4A/B, RBX1, VHL) vs. ABCB1 (MDR1 efflux),
  orthogonalizing modality advantage against ABCB1 to isolate intracellular signaling stoichiometry.
- Requires cross-platform MS proteomics replication across BOTH Sanger ProCan DIA-MS and Broad CCLE TMT-MS.
- Enforces strict inside-fold preprocessing, missing-value handling, ABCB1 adjustment, and nested ridge penalty
  tuning in stratified 5-fold cross-validation (20 repeats + 1,000 bootstrap 95% CIs; zero test-fold leakage).
- Applies a strict 100%-HGNC-human-kinase target filter (zero AR/MMP/agonist contamination) across 285 pure
  kinase inhibitors (76 primary kinases, N >= 200 cell lines each).
"""

import csv
import gzip
import json
import math
import os
import random
import re
import xml.etree.ElementTree as ET
import zipfile

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA_DIR = os.path.join(BASE_DIR, "data", "step2c_depmap")
OUT_DIR = os.path.join(BASE_DIR, "analysis", "step2c_depmap", "results")
os.makedirs(OUT_DIR, exist_ok=True)


# ==============================================================================
# 1. Exact Pure-Python Statistical & Leak-Free ML Utilities
# ==============================================================================

def norm_cl(s):
    return re.sub(r"[^A-Z0-9]", "", (s or "").upper())


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def variance(xs, ddof=1):
    n = len(xs)
    if n <= ddof:
        return 0.0
    m = mean(xs)
    return sum((x - m) ** 2 for x in xs) / (n - ddof)


def std(xs, ddof=1):
    return math.sqrt(max(0.0, variance(xs, ddof=ddof)))


def median(xs):
    if not xs:
        return 0.0
    s = sorted(xs)
    n = len(s)
    mid = n // 2
    return s[mid] if n % 2 == 1 else 0.5 * (s[mid - 1] + s[mid])


def quantile(xs, q):
    if not xs:
        return 0.0
    s = sorted(xs)
    pos = q * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = min(len(s) - 1, lo + 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def _betacf(a, b, x):
    max_it = 200
    eps = 3.0e-12
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_it + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc_reg(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def student_t_two_sided_p(t_val, df):
    if df <= 0 or math.isnan(t_val):
        return 1.0
    if math.isinf(t_val):
        return 0.0
    x = df / (df + t_val * t_val)
    return max(0.0, min(1.0, betainc_reg(0.5 * df, 0.5, x)))


def pearson_test(xs, ys):
    n = len(xs)
    if n < 4:
        return 0.0, 1.0, n
    mx, my = mean(xs), mean(ys)
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    if vx <= 1e-18 or vy <= 1e-18:
        return 0.0, 1.0, n
    r = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(vx * vy)
    r = max(-0.999999999, min(0.999999999, r))
    t_stat = r * math.sqrt((n - 2) / max(1e-18, 1.0 - r * r))
    return r, student_t_two_sided_p(t_stat, n - 2), n


def rankdata(vals):
    idx = sorted(range(len(vals)), key=lambda i: vals[i])
    ranks = [0.0] * len(vals)
    i = 0
    n = len(vals)
    while i < n:
        j = i
        while j + 1 < n and vals[idx[j + 1]] == vals[idx[i]]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[idx[k]] = avg
        i = j + 1
    return ranks


def spearman_test(xs, ys):
    if len(xs) < 4:
        return 0.0, 1.0, len(xs)
    return pearson_test(rankdata(xs), rankdata(ys))


def welch_t_test(x1, x2):
    n1, n2 = len(x1), len(x2)
    if n1 < 2 or n2 < 2:
        return 0.0, 1.0
    m1, m2 = mean(x1), mean(x2)
    v1, v2 = variance(x1, 1), variance(x2, 1)
    se2 = v1 / n1 + v2 / n2
    if se2 <= 1e-30:
        return 0.0, 1.0
    t_stat = (m1 - m2) / math.sqrt(se2)
    num = se2 * se2
    den = (v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)
    df = num / den if den > 0 else (n1 + n2 - 2)
    return t_stat, student_t_two_sided_p(t_stat, df)


def paired_t_test(x1, x2):
    diffs = [a - b for a, b in zip(x1, x2)]
    n = len(diffs)
    if n < 2:
        return 0.0, 1.0
    md = mean(diffs)
    sd = std(diffs, 1)
    if sd <= 1e-30:
        return 0.0, 1.0
    t_stat = md / (sd / math.sqrt(n))
    return t_stat, student_t_two_sided_p(t_stat, n - 1)


def exact_binomial_two_sided_p(k, n, p0=0.5):
    if n <= 0:
        return 1.0

    def log_pmf(j):
        return (
            math.lgamma(n + 1)
            - math.lgamma(j + 1)
            - math.lgamma(n - j + 1)
            + j * math.log(p0)
            + (n - j) * math.log(1.0 - p0)
        )

    obs_lp = log_pmf(k)
    total_p = 0.0
    for j in range(n + 1):
        lp = log_pmf(j)
        if lp <= obs_lp + 1e-12:
            total_p += math.exp(lp)
    return min(1.0, total_p)


def fisher_exact_two_sided(a, b, c, d):
    """Exact two-sided Fisher's test on [[a, b], [c, d]]."""
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    if n == 0:
        return 1.0
    lo = max(0, c1 - r2)
    hi = min(r1, c1)

    def log_hyper(x):
        return (
            math.lgamma(r1 + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1)
            + math.lgamma(r2 + 1) - math.lgamma(c1 - x + 1) - math.lgamma(r2 - (c1 - x) + 1)
            - (math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1))
        )

    obs_lp = log_hyper(a)
    p_sum = 0.0
    for x in range(lo, hi + 1):
        lp = log_hyper(x)
        if lp <= obs_lp + 1e-12:
            p_sum += math.exp(lp)
    return min(1.0, p_sum)


def bh_fdr(pvals):
    m = len(pvals)
    if m == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda t: t[1])
    qvals = [1.0] * m
    running_min = 1.0
    for rank_rev in range(m - 1, -1, -1):
        orig_idx, p = indexed[rank_rev]
        rank = rank_rev + 1
        q = min(1.0, p * m / rank)
        if q < running_min:
            running_min = q
        qvals[orig_idx] = running_min
    return qvals


def stouffer_meta_p(r1, p1, n1, r2, p2, n2):
    """Signed sample-size-weighted Stouffer Z meta-analysis across two independent cohorts."""
    def p_to_abs_z(p):
        # Invert erfc(z / sqrt(2)) = p via Newton/bisection
        p = max(1e-300, min(1.0, p))
        if p >= 1.0:
            return 0.0
        lo, hi = 0.0, 40.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if math.erfc(mid / math.sqrt(2.0)) > p:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    z1 = (1.0 if r1 >= 0 else -1.0) * p_to_abs_z(p1)
    z2 = (1.0 if r2 >= 0 else -1.0) * p_to_abs_z(p2)
    w1, w2 = math.sqrt(max(1, n1)), math.sqrt(max(1, n2))
    z_meta = (w1 * z1 + w2 * z2) / math.sqrt(w1 * w1 + w2 * w2)
    p_meta = math.erfc(abs(z_meta) / math.sqrt(2.0))
    return z_meta, p_meta


def ols_residualize(ys, xs):
    """Returns residuals y - (a + b*x), intercept a, slope b."""
    n = len(ys)
    mx, my = mean(xs), mean(ys)
    vx = sum((x - mx) ** 2 for x in xs)
    if vx <= 1e-18:
        return [y - my for y in ys], my, 0.0
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / vx
    a = my - b * mx
    return [y - (a + b * x) for x, y in zip(xs, ys)], a, b


def solve_linear_system(A, b):
    """Gaussian elimination with partial pivoting for p x p SPD ridge systems."""
    p = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(p):
        piv = max(range(col, p), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        if abs(diag) < 1e-15:
            diag = 1e-15
        for c in range(col, p + 1):
            M[col][c] /= diag
        for r in range(p):
            if r != col and M[r][col] != 0.0:
                factor = M[r][col]
                for c in range(col, p + 1):
                    M[r][c] -= factor * M[col][c]
    return [M[i][p] for i in range(p)]


def fit_ridge(X_tr, y_tr, lam):
    """Fits intercept + L2-penalized weights strictly on standardized X_tr."""
    n = len(X_tr)
    p = len(X_tr[0])
    y_mean = mean(y_tr)
    yc = [y - y_mean for y in y_tr]
    XtX = [[0.0] * p for _ in range(p)]
    Xty = [0.0] * p
    for i in range(n):
        xi = X_tr[i]
        yi = yc[i]
        for j in range(p):
            xij = xi[j]
            if xij != 0.0:
                Xty[j] += xij * yi
                for k in range(j, p):
                    XtX[j][k] += xij * xi[k]
    for j in range(p):
        for k in range(j):
            XtX[j][k] = XtX[k][j]
        XtX[j][j] += lam
    w = solve_linear_system(XtX, Xty)
    return y_mean, w


def predict_ridge(X, intercept, w):
    return [intercept + sum(wj * xj for wj, xj in zip(w, row)) for row in X]


def roc_auc_score(y_true, y_score):
    """Exact Wilcoxon-Mann-Whitney ROC-AUC with tie handling."""
    pos = [s for y, s in zip(y_true, y_score) if y == 1]
    neg = [s for y, s in zip(y_true, y_score) if y == 0]
    if not pos or not neg:
        return 0.5
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn:
                wins += 1.0
            elif sp == sn:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def pr_auc_score(y_true, y_score):
    """Average precision / PR-AUC."""
    n_pos = sum(y_true)
    if n_pos == 0:
        return 0.0
    pairs = sorted(zip(y_score, y_true), key=lambda t: t[0], reverse=True)
    tp = 0
    ap = 0.0
    for idx, (_, y) in enumerate(pairs, 1):
        if y == 1:
            tp += 1
            ap += tp / idx
    return ap / n_pos


def inside_fold_preprocess(raw_X_tr, raw_X_te, add_missing_flags=True):
    """
    Strictly fits median imputation + mean/SD standardization ONLY on raw_X_tr,
    then transforms raw_X_tr and raw_X_te independently (zero data leakage!).
    """
    p = len(raw_X_tr[0])
    medians = []
    has_missing = []
    for j in range(p):
        obs = [row[j] for row in raw_X_tr if row[j] is not None and not math.isnan(row[j])]
        medians.append(median(obs) if obs else 0.0)
        # Check if feature has >=3 missing entries in training fold to warrant an indicator
        miss_cnt = sum(1 for row in raw_X_tr if row[j] is None or math.isnan(row[j]))
        has_missing.append(add_missing_flags and miss_cnt >= 3)

    def impute(rows):
        out = []
        for row in rows:
            new_r = []
            flags = []
            for j in range(p):
                v = row[j]
                is_m = (v is None) or math.isnan(v)
                new_r.append(medians[j] if is_m else v)
                if has_missing[j]:
                    flags.append(1.0 if is_m else 0.0)
            out.append(new_r + flags)
        return out

    imp_tr = impute(raw_X_tr)
    imp_te = impute(raw_X_te)
    p_tot = len(imp_tr[0])
    means = [mean([r[j] for r in imp_tr]) for j in range(p_tot)]
    sds = [std([r[j] for r in imp_tr], 1) for j in range(p_tot)]
    sds = [s if s > 1e-12 else 1.0 for s in sds]

    std_tr = [[(r[j] - means[j]) / sds[j] for j in range(p_tot)] for r in imp_tr]
    std_te = [[(r[j] - means[j]) / sds[j] for j in range(p_tot)] for r in imp_te]
    return std_tr, std_te


def run_block_ridge_nested_cv(
    blocks_list,
    y_cont,
    y_bin,
    strata,
    candidate_pool=None,
    top_k_candidates=15,
    n_splits=5,
    n_repeats=10,
    seed=20261113,
):
    """
    Leak-free repeated stratified K-fold nested Multi-Block Ridge CV:
    - Fixed fold splits across models when given identical seed & strata!
    - Each biological feature block (e.g., Block 1 = Genotype+DT, Block 2 = Efflux+E3,
      Block 3 = Signaling Omics) receives its own block-specific L2 penalty lambda_b tuned via
      inner 4-fold CV strictly inside tr_idx (preventing high-dimensional omics shrinkage from
      crushing low-dimensional pharmacokinetic/genetic weights!).
    - Trains separate inside-fold predictors for y_cont (continuous sub-uM modality advantage) AND
      y_bin (binary cytostatic-to-cytotoxic rescue at <=3.33 uM), with zero test-fold leakage.
    """
    n = len(y_cont)
    rng = random.Random(seed)
    lambdas = [0.5, 2.0, 10.0, 30.0, 100.0, 300.0, 1000.0]

    by_stratum = {}
    for i, s in enumerate(strata):
        by_stratum.setdefault(s, []).append(i)

    oos_cont_accum = [0.0] * n
    oos_bin_accum = [0.0] * n
    oos_counts = [0] * n
    rep_r = []
    rep_roc = []
    selected_freq = {}

    def fit_predict_blocks_fold(tr_idx, te_idx, y_target, track_freq=False):
        cur_res_tr = [float(y_target[i]) for i in tr_idx]
        cur_pred_te = [0.0] * len(te_idx)
        fold_blocks = list(blocks_list)

        if candidate_pool is not None:
            c_names, c_mat = candidate_pool
            scored_cands = []
            for cj in range(len(c_names)):
                xs_c, ys_c = [], []
                for loc_i, glob_i in enumerate(tr_idx):
                    v = c_mat[glob_i][cj]
                    if v is not None and not math.isnan(v):
                        xs_c.append(v)
                        ys_c.append(cur_res_tr[loc_i])
                if len(xs_c) >= 120:
                    rc_val, _, _ = pearson_test(xs_c, ys_c)
                    scored_cands.append((abs(rc_val), cj))
            scored_cands.sort(reverse=True)
            chosen_js = [cj for _, cj in scored_cands[:top_k_candidates]]
            if track_freq:
                for cj in chosen_js:
                    selected_freq[c_names[cj]] = selected_freq.get(c_names[cj], 0) + 1
            fold_blocks.append([[c_mat[i][cj] for cj in chosen_js] for i in range(n)])

        for blk in fold_blocks:
            B_tr = [blk[i] for i in tr_idx]
            B_te = [blk[i] for i in te_idx]
            best_lam = 100.0
            best_mse = float("inf")
            for lam in lambdas:
                inner_sq = 0.0
                inner_n = 0
                for infold in range(4):
                    in_te = [j for j in range(len(tr_idx)) if j % 4 == infold]
                    in_tr = [j for j in range(len(tr_idx)) if j % 4 != infold]
                    in_X_tr, in_X_te = inside_fold_preprocess(
                        [B_tr[j] for j in in_tr],
                        [B_tr[j] for j in in_te],
                        add_missing_flags=False,
                    )
                    b0, w = fit_ridge(in_X_tr, [cur_res_tr[j] for j in in_tr], lam)
                    in_p = predict_ridge(in_X_te, b0, w)
                    for pv, tv in zip(in_p, [cur_res_tr[j] for j in in_te]):
                        inner_sq += (pv - tv) ** 2
                        inner_n += 1
                mse = inner_sq / max(1, inner_n)
                if mse < best_mse:
                    best_mse = mse
                    best_lam = lam

            X_tr_std, X_te_std = inside_fold_preprocess(B_tr, B_te, add_missing_flags=False)
            b0, w = fit_ridge(X_tr_std, cur_res_tr, best_lam)
            tr_p = predict_ridge(X_tr_std, b0, w)
            te_p = predict_ridge(X_te_std, b0, w)
            cur_res_tr = [r - p for r, p in zip(cur_res_tr, tr_p)]
            cur_pred_te = [a + b for a, b in zip(cur_pred_te, te_p)]

        return cur_pred_te

    for _ in range(n_repeats):
        folds = [[] for _ in range(n_splits)]
        t_cur = 0
        for s_key in sorted(by_stratum.keys()):
            idxs = by_stratum[s_key][:]
            rng.shuffle(idxs)
            for idx in idxs:
                folds[t_cur % n_splits].append(idx)
                t_cur += 1

        preds_c = [0.0] * n
        preds_b = [0.0] * n
        for f_idx in range(n_splits):
            te_set = set(folds[f_idx])
            tr_idx = [i for i in range(n) if i not in te_set]
            te_idx = folds[f_idx]

            te_c = fit_predict_blocks_fold(tr_idx, te_idx, y_cont, track_freq=True)
            te_b = fit_predict_blocks_fold(tr_idx, te_idx, y_bin, track_freq=False)
            for i_local, i_global in enumerate(te_idx):
                preds_c[i_global] = te_c[i_local]
                preds_b[i_global] = te_b[i_local]
                oos_cont_accum[i_global] += te_c[i_local]
                oos_bin_accum[i_global] += te_b[i_local]
                oos_counts[i_global] += 1

        rep_r.append(pearson_test(y_cont, preds_c)[0])
        rep_roc.append(roc_auc_score(y_bin, preds_b))

    mean_oos_cont = [oos_cont_accum[i] / max(1, oos_counts[i]) for i in range(n)]
    mean_oos_bin = [oos_bin_accum[i] / max(1, oos_counts[i]) for i in range(n)]
    agg_r, agg_r_p, _ = pearson_test(y_cont, mean_oos_cont)
    agg_rho, agg_rho_p, _ = spearman_test(y_cont, mean_oos_cont)
    agg_rmse = math.sqrt(mean([(p - y) ** 2 for p, y in zip(mean_oos_cont, y_cont)]))
    agg_mae = mean([abs(p - y) for p, y in zip(mean_oos_cont, y_cont)])
    agg_roc = roc_auc_score(y_bin, mean_oos_bin)
    agg_pr = pr_auc_score(y_bin, mean_oos_bin)

    pos_rate = sum(y_bin) / len(y_bin)
    thresh = quantile(mean_oos_bin, 1.0 - pos_rate)
    tp = sum(1 for y, p in zip(y_bin, mean_oos_bin) if y == 1 and p >= thresh)
    fp = sum(1 for y, p in zip(y_bin, mean_oos_bin) if y == 0 and p >= thresh)
    tn = sum(1 for y, p in zip(y_bin, mean_oos_bin) if y == 0 and p < thresh)
    fn = sum(1 for y, p in zip(y_bin, mean_oos_bin) if y == 1 and p < thresh)

    b_rng = random.Random(seed + 999)
    boot_r, boot_roc = [], []
    for _ in range(1000):
        b_idx = [b_rng.randrange(n) for _ in range(n)]
        by = [y_cont[i] for i in b_idx]
        bpc = [mean_oos_cont[i] for i in b_idx]
        bb = [y_bin[i] for i in b_idx]
        bpb = [mean_oos_bin[i] for i in b_idx]
        boot_r.append(pearson_test(by, bpc)[0])
        boot_roc.append(roc_auc_score(bb, bpb))

    n_feat_raw = sum(len(blk[0]) for blk in blocks_list) + (top_k_candidates if candidate_pool is not None else 0)
    out_res = {
        "n_samples": n,
        "n_features_raw": n_feat_raw,
        "oos_pearson_r": round(agg_r, 4),
        "oos_pearson_p": agg_r_p,
        "oos_pearson_r_ci95": [round(quantile(boot_r, 0.025), 4), round(quantile(boot_r, 0.975), 4)],
        "oos_spearman_rho": round(agg_rho, 4),
        "oos_spearman_p": agg_rho_p,
        "oos_rmse": round(agg_rmse, 4),
        "oos_mae": round(agg_mae, 4),
        "oos_cytotoxic_roc_auc": round(agg_roc, 4),
        "oos_cytotoxic_roc_ci95": [round(quantile(boot_roc, 0.025), 4), round(quantile(boot_roc, 0.975), 4)],
        "oos_cytotoxic_pr_auc": round(agg_pr, 4),
        "across_repeats_mean_r": round(mean(rep_r), 4),
        "across_repeats_sd_r": round(std(rep_r, 1), 4),
        "confusion_matrix_prevalence_matched": {"tp": tp, "fp": fp, "tn": tn, "fn": fn, "threshold": round(thresh, 4)},
        "_oos_preds_cont": mean_oos_cont,
        "_oos_preds_bin": mean_oos_bin,
    }
    if selected_freq:
        total_folds = n_splits * n_repeats
        top_sel = sorted(selected_freq.items(), key=lambda t: t[1], reverse=True)[:15]
        out_res["top_inside_fold_selected_features"] = [
            {"feature": k, "selected_folds": v, "pct_folds": round(100.0 * v / total_folds, 1)}
            for k, v in top_sel
        ]
    return out_res


def paired_bootstrap_delta(y_cont, y_bin, res_a, res_b, seed=20261114):
    """Bootstrap 95% CI and two-sided empirical p-value for Model B minus Model A."""
    n = len(y_cont)
    rng = random.Random(seed)
    pac, pbc = res_a["_oos_preds_cont"], res_b["_oos_preds_cont"]
    pab, pbb = res_a["_oos_preds_bin"], res_b["_oos_preds_bin"]
    dr_list, droc_list = [], []
    for _ in range(1000):
        idx = [rng.randrange(n) for _ in range(n)]
        yc = [y_cont[i] for i in idx]
        yb = [y_bin[i] for i in idx]
        dr_list.append(pearson_test(yc, [pbc[i] for i in idx])[0] - pearson_test(yc, [pac[i] for i in idx])[0])
        droc_list.append(roc_auc_score(yb, [pbb[i] for i in idx]) - roc_auc_score(yb, [pab[i] for i in idx]))
    p_dr = 2.0 * min(sum(1 for v in dr_list if v <= 0) / 1000.0, sum(1 for v in dr_list if v >= 0) / 1000.0)
    p_droc = 2.0 * min(sum(1 for v in droc_list if v <= 0) / 1000.0, sum(1 for v in droc_list if v >= 0) / 1000.0)
    return {
        "delta_pearson_r": round(pearson_test(y_cont, pbc)[0] - pearson_test(y_cont, pac)[0], 4),
        "delta_pearson_r_ci95": [round(quantile(dr_list, 0.025), 4), round(quantile(dr_list, 0.975), 4)],
        "delta_pearson_r_boot_p": max(0.001, round(p_dr, 4)),
        "delta_roc_auc": round(roc_auc_score(y_bin, pbb) - roc_auc_score(y_bin, pab), 4),
        "delta_roc_auc_ci95": [round(quantile(droc_list, 0.025), 4), round(quantile(droc_list, 0.975), 4)],
        "delta_roc_auc_boot_p": max(0.001, round(p_droc, 4)),
    }


# ==============================================================================
# 2. Strict Human Kinome Definition (Manning / HGNC Canonical Kinase Symbols)
# ==============================================================================

STRICT_KINASE_PATTERNS = re.compile(
    r"^(AAK1|ABL[12]|ACVR[12][ABCL]?|ADCK[1-5]|AKT[123]|ALK|ALPK[123]|AMHR2|ANKK1|ARAF|ATM|ATR|AURK[ABC]|AXL|"
    r"BUB1B?|BMPR[12][AB]?|BMX|BRAF|BRSK[12]|BTK|CAMK[124][ABDG]?|CAMKK[12]|CASK|CDC42BP[ABG]|CDC7|"
    r"CDK\d+|CDKL[1-5]|CHEK[12]|CIT|CLK[1-4]|CSF1R|CSK|CSNK[12][A-Z0-9]+|DAPK[123]|DCAMKL[12]|DCLK[123]|DDR[12]|DMPK|"
    r"DYRK[1-4][AB]?|EEF2K|EGFR|EIF2AK[1-4]|EPHA\d+|EPHB\d+|ERBB[234]|ERN[12]|FER|FES|FGFR[1-4]|FGR|FLT[134]|FRK|FYN|"
    r"GAK|GRK[1-7]|GSG2|GSK3[AB]|HCK|HIPK[1-4]|HUNK|ICK|IGF1R|IKBKB|IKBKE|ILK|INSR|INSRR|IRAK[1-4]|ITK|"
    r"JAK[123]|KDR|KIT|KSR[12]|LATS[12]|LCK|LIMK[12]|LRRK[12]|LTK|LYN|MAK|MAP2K[1-7]|MAP3K\d+|MAP4K[1-5]|MAPK\d+|"
    r"MAPKAPK[235]|MARK[1-4]|MAST[1-4]|MASTL|MATK|MELK|MERTK|MET|MKNK[12]|MLKL|MST1R|MTOR|MUSK|MYLK[234]?|"
    r"NEK\d+|NIM1K|NLK|NTRK[123]|NUAK[12]|OXSR1|PAK[1-6]|PBK|PDGFRA|PDGFRB|PDK[1-4]|PDPK1|PEAK1|PHKG[12]|"
    r"PIK3C[ABD]|PIK3CG|PI4K[2A-Z0-9]+|PIM[123]|PINK1|PKMYT1|PKN[123]|PLK[1-4]|PRKAA[12]|PRKACA|PRKACB|PRKACG|"
    r"PRKC[ABDEGHIQZ]|PRKD[123]|PRKDC|PRKG[12]|PRKX|PRP4K|PTK[267]|RAF1|RET|RIOK[123]|RIPK[1-4]|ROCK[12]|"
    r"ROR[12]|ROS1|RPS6KA[1-6]|RPS6KB[12]|SBK1|SGK[123]|SIK[123]|SLK|SMG1|SNRK|SRC|SRMS|SRPK[123]|"
    r"STK\d+[AB]?|SYK|TAOK[123]|TBK1|TEC|TEK|TESK[12]|TGFBR[12]|TIE1|TLK[12]|TNIK|TNK[12]|TP53RK|TRIB[123]|"
    r"TRPM[67]|TSSK[1-6]|TTK|TXK|TYK2|TYRO3|ULK[1-4]|VRK[123]|WEE[12]|WNK[1-4]|YES1|ZAK|ZAP70)$"
)

MANUAL_ALIASES = {
    "OVCAR3": "NIHOVCAR3",
    "NCISNU1": "SNU1",
    "RAMOSRA1": "RAMOS",
    "PECAPJ41CLD2": "PECAPJ41CLONED2",
    "ISHIKAWA": "ISHIKAWAHERAKLIO02ER",
}


def col_idx_excel(ref):
    n = 0
    for ch in ref:
        if ch.isalpha():
            n = n * 26 + (ord(ch.upper()) - 64)
        else:
            break
    return n - 1


def main():
    print("Loading DepMap 24Q2 Model metadata, Sanger CMP mapping & Somatic Mutations...")
    alias_to_depmap = {}
    sanger_to_depmap = {}
    depmap_lineage = {}
    depmap_name = {}

    with open(os.path.join(DATA_DIR, "depmap_24q2", "Model.csv"), encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            mid = row["ModelID"]
            depmap_lineage[mid] = row.get("OncotreeLineage", "") or "Other"
            depmap_name[mid] = row.get("CellLineName") or row.get("StrippedCellLineName") or mid
            for col in ("StrippedCellLineName", "CellLineName", "CCLEName"):
                v = row.get(col, "")
                if v:
                    alias_to_depmap[norm_cl(v.split("_")[0] if col == "CCLEName" else v)] = mid
            if row.get("SangerModelID"):
                sanger_to_depmap[row["SangerModelID"]] = mid

    with gzip.open(os.path.join(DATA_DIR, "proteomics", "model_list_cmp.csv"), "rt", encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            sid = row.get("model_id", "")
            bid = row.get("BROAD_ID", "")
            mname = row.get("model_name", "")
            if bid:
                sanger_to_depmap[sid] = bid
                alias_to_depmap.setdefault(norm_cl(mname), bid)
            elif norm_cl(mname) in alias_to_depmap:
                sanger_to_depmap[sid] = alias_to_depmap[norm_cl(mname)]

    hotspot = {}
    with open(os.path.join(DATA_DIR, "depmap_24q2", "OmicsSomaticMutationsMatrixHotspot.csv"), encoding="utf-8-sig") as f:
        r = csv.reader(f)
        hdr = next(r)
        cmap = {i: h.split(" ")[0] for i, h in enumerate(hdr[1:], 1)}
        for row in r:
            hotspot[row[0]] = {g for i, g in cmap.items() if row[i] and float(row[i]) > 0}

    damaging = {}
    with gzip.open(os.path.join(DATA_DIR, "depmap_24q2", "OmicsSomaticMutationsMatrixDamaging.csv.gz"), "rt") as f:
        r = csv.reader(f)
        hdr = next(r)
        cmap = {i: h.split(" ")[0] for i, h in enumerate(hdr[1:], 1)}
        for row in r:
            damaging[row[0]] = {g for i, g in cmap.items() if row[i] and float(row[i]) > 0}

    # ==========================================================================
    # Load AstraZeneca / Horizon Pan-Cancer AKT Modality Screen (OSF us45v)
    # ==========================================================================
    print("Parsing OSF us45v AZ cell-line doubling times, 288-line QC summary, and 25,254 raw GI wells...")
    doubling_time = {}
    az_panel_tissue = {}
    with zipfile.ZipFile(os.path.join(DATA_DIR, "osf_us45v_akt_screen", "R20320_Cell_Line_Panel.xlsx")) as z:
        ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
        ss = [
            "".join(t.text or "" for t in si.iter(ns + "t"))
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(ns + "si")
        ]
        sroot = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for r in sroot.findall(".//" + ns + "row")[1:]:
            d = {}
            for c in r.findall(ns + "c"):
                idx = col_idx_excel(c.attrib["r"])
                t = c.attrib.get("t")
                v = c.find(ns + "v")
                if v is not None and v.text is not None:
                    d[idx] = ss[int(v.text)] if t == "s" else v.text
            cl_nm = (d.get(0) or "").strip()
            tis = (d.get(1) or "").strip()
            dt_s = (d.get(4) or "").strip()
            if cl_nm:
                ncl = norm_cl(cl_nm)
                if tis:
                    az_panel_tissue[ncl] = tis
                if dt_s:
                    try:
                        doubling_time[ncl] = float(dt_s)
                    except ValueError:
                        pass

    az_288 = {}
    with open(os.path.join(DATA_DIR, "osf_us45v_akt_screen", "data_input__AKT_Horizon data_288lines.csv"), encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            cl = row["Cell_Line_Name"].strip()
            ncl = norm_cl(cl)
            drug = row["DrugName"].strip()
            did = alias_to_depmap.get(MANUAL_ALIASES.get(ncl, ncl))
            az_288.setdefault(
                ncl,
                {
                    "cell_line": cl,
                    "depmap_id": did,
                    "disease_type": row["DiseaseType"].strip(),
                    "doubling_time_h": doubling_time.get(ncl),
                    "drugs": {},
                },
            )

            def fv(col):
                v = (row.get(col) or "").strip()
                return float(v) if v and v != "NA" else None

            az_288[ncl]["drugs"][drug] = {
                "GI50": fv("GI50"),
                "GI50_adj": fv("GI50_adj"),
                "pGI50": fv("pGI50"),
                "GI100": fv("GI100"),
                "AUC": fv("AUC"),
                "MaxResp": fv("Max_ Response "),
            }

    # Parse all 25,254 raw Day-0-normalized GI wells
    DOSE_GRID_UM = [round(10.0 / (3.0 ** (8 - k)), 6) for k in range(9)]
    well_data = {}
    raw_cl_display = {}
    total_raw_wells = 0
    with zipfile.ZipFile(os.path.join(DATA_DIR, "osf_us45v_akt_screen", "Raw_data_GI_normalisation.xlsx")) as z:
        ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
        ss = [
            "".join(t.text or "" for t in si.iter(ns + "t"))
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(ns + "si")
        ]
        sroot = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for r in sroot.findall(".//" + ns + "row")[1:]:
            d = {}
            for c in r.findall(ns + "c"):
                idx = col_idx_excel(c.attrib["r"])
                t = c.attrib.get("t")
                v = c.find(ns + "v")
                if v is not None and v.text is not None:
                    d[idx] = ss[int(v.text)] if t == "s" else v.text
            cl = (d.get(6) or "").strip()
            cpd = (d.get(15) or "").strip().replace("AZD_", "")
            conc_s = (d.get(16) or "").strip()
            gi_s = (d.get(17) or "").strip()
            if cl and cpd and conc_s and gi_s:
                total_raw_wells += 1
                conc = float(conc_s)
                k_step = max(0, min(8, int(round(8.0 + math.log(conc / 10.0) / math.log(3.0)))))
                ncl = norm_cl(cl)
                raw_cl_display[ncl] = cl
                well_data.setdefault((ncl, cpd), {}).setdefault(k_step, []).append(float(gi_s))

    all_302_ncls = sorted(
        set(
            k[0]
            for k in well_data
            if (k[0], "Ipatasertib") in well_data
            and (k[0], "INY-050-040") in well_data
            and (k[0], "INY-03-041") in well_data
        )
    )
    qc_288_ncls = sorted(ncl for ncl in az_288 if ncl in set(all_302_ncls))
    print(f"  Verified {total_raw_wells} raw GI wells across {len(all_302_ncls)} complete 3-drug cell lines ({len(qc_288_ncls)} in AZ 288 QC subset).")

    raw_curves = {}
    for ncl in all_302_ncls:
        raw_curves[ncl] = {}
        for cpd in ["Ipatasertib", "INY-03-041", "INY-050-040"]:
            dmap = well_data[(ncl, cpd)]
            dose_means = [mean(dmap[k]) for k in range(9)]
            raw_curves[ncl][cpd] = {
                "dose_means": dose_means,  # k=0..8 (1.52 nM .. 10.0 uM)
                "gi_le1uM": mean(dose_means[:7]),   # 1.52 nM .. 1.11 uM (7 selective sub-uM doses)
                "gi_le3uM": mean(dose_means[:8]),   # 1.52 nM .. 3.33 uM (8 doses, excluding 10 uM tox spike!)
                "gi_all9": mean(dose_means),
                "gi_370nM": dose_means[5],
                "gi_1_11uM": dose_means[6],
                "gi_3_33uM": dose_means[7],
                "gi_10uM": dose_means[8],
                "tox_jump_3_to_10": dose_means[8] - dose_means[7],
            }

    # ==========================================================================
    # Load Omics: TPM Expression, Chronos CRISPR, CCLE RPPA, ProCan DIA-MS, CCLE TMT-MS
    # ==========================================================================
    print("Loading DepMap RNA-seq TPM covariates, Chronos CRISPR, CCLE RPPA, Sanger ProCan DIA-MS & Broad CCLE TMT-MS...")
    tpm_genes_wanted = {
        "ABCB1", "ABCG2", "ABCC1", "CRBN", "DDB1", "CUL4A", "CUL4B", "RBX1", "VHL", "CUL2",
        "AKT1", "AKT2", "AKT3", "CDKN2A", "CDKN1A", "CDKN1B", "CDK4", "CDK6", "CCND1", "CCNE1", "RB1",
        "PPP2CA", "PPP2R1A", "PPP2R2A", "ENSA", "PHLPP1", "SQLE", "MSMO1", "HMGCS1", "LSS", "MAPK8", "PARP1",
    }
    tpm = {}
    with gzip.open(os.path.join(DATA_DIR, "depmap_24q2", "OmicsExpressionProteinCodingGenesTPMLogp1.csv.gz"), "rt") as f:
        r = csv.reader(f)
        hdr = next(r)
        cmap = {i: h.split(" ")[0] for i, h in enumerate(hdr[1:], 1) if h.split(" ")[0] in tpm_genes_wanted}
        for row in r:
            tpm[row[0]] = {g: float(row[i]) for i, g in cmap.items() if row[i] and row[i] != "NA"}

    extra_crispr = {
        "CDKN2A", "CDKN1A", "CDKN1B", "RB1", "CCND1", "CCNE1", "RPTOR", "RICTOR",
        "PTPN11", "PPP2CA", "PPP2R1A", "ENSA", "PTEN", "KRAS", "NRAS", "HRAS",
    }
    crispr = {}
    with gzip.open(os.path.join(DATA_DIR, "depmap_24q2", "CRISPRGeneEffect.csv.gz"), "rt") as f:
        r = csv.reader(f)
        hdr = next(r)
        cmap = {}
        for i, h in enumerate(hdr[1:], 1):
            g = h.split(" ")[0]
            if STRICT_KINASE_PATTERNS.match(g) or g in extra_crispr:
                cmap[i] = g
        for row in r:
            crispr[row[0]] = {g: float(row[i]) for i, g in cmap.items() if row[i] and row[i] != "NA"}

    rppa = {}
    with gzip.open(os.path.join(DATA_DIR, "proteomics", "CCLE_RPPA_19Q3.tsv.gz"), "rt") as f:
        f.readline()
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 4 and p[2] != "NA":
                rppa.setdefault(p[3], {})[p[1]] = float(p[2])

    procan = {}
    with zipfile.ZipFile(os.path.join(DATA_DIR, "proteomics", "ProCan_proteomics.zip")) as z:
        with z.open("Protein_matrix_averaged_20221214.tsv") as zf:
            zf.readline()
            syms = zf.readline().decode("utf-8").rstrip("\r\n").split("\t")
            zf.readline()
            for raw_ln in zf:
                p = raw_ln.decode("utf-8", "replace").rstrip("\r\n").split("\t")
                if len(p) >= 2:
                    did = sanger_to_depmap.get(p[1]) or alias_to_depmap.get(norm_cl(p[0]))
                    if did:
                        procan[did] = {
                            syms[i]: float(p[i])
                            for i in range(2, min(len(syms), len(p)))
                            if syms[i] and p[i] != ""
                        }

    ccle_ms_lists = {}
    with gzip.open(os.path.join(DATA_DIR, "proteomics", "CCLE_MS_proteomics_20Q2.tsv.gz"), "rt") as f:
        f.readline()
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 5 and p[4] != "NA" and p[2] != "NA" and p[2] != "":
                ccle_ms_lists.setdefault(p[0], {}).setdefault(p[2], []).append(float(p[4]))
    ccle_ms = {did: {g: mean(vs) for g, vs in gd.items()} for did, gd in ccle_ms_lists.items()}

    # ==========================================================================
    # PILLAR 1: Pan-Cancer AKT Degrader vs. Catalytic Inhibitor Analysis
    # ==========================================================================
    print("Running Pillar 1: Pan-Cancer AKT Modality Discordance, Dose-Resolved Cytotoxicity & Dual-MS Biomarkers...")

    def summarize_dose_grid(ncl_list):
        n_tot = len(ncl_list)
        per_drug = {}
        for cpd in ["Ipatasertib", "INY-03-041", "INY-050-040"]:
            dose_rows = []
            for k, conc_um in enumerate(DOSE_GRID_UM):
                vals = [raw_curves[ncl][cpd]["dose_means"][k] for ncl in ncl_list]
                n_gi50 = sum(1 for v in vals if v >= 0.5)
                n_cyto = sum(1 for v in vals if v > 1.0)
                dose_rows.append(
                    {
                        "dose_index": k + 1,
                        "conc_uM": conc_um,
                        "mean_GI": round(mean(vals), 4),
                        "median_GI": round(median(vals), 4),
                        "n_ge_GI50": n_gi50,
                        "pct_ge_GI50": round(100.0 * n_gi50 / n_tot, 2),
                        "n_cytotoxic_GI_gt_1": n_cyto,
                        "pct_cytotoxic_GI_gt_1": round(100.0 * n_cyto / n_tot, 2),
                    }
                )
            jumps = [raw_curves[ncl][cpd]["tox_jump_3_to_10"] for ncl in ncl_list]
            le1 = [raw_curves[ncl][cpd]["gi_le1uM"] for ncl in ncl_list]
            le3 = [raw_curves[ncl][cpd]["gi_le3uM"] for ncl in ncl_list]
            per_drug[cpd] = {
                "dose_profile": dose_rows,
                "mean_GI_le1_11uM": round(mean(le1), 4),
                "median_GI_le1_11uM": round(median(le1), 4),
                "mean_GI_le3_33uM": round(mean(le3), 4),
                "mean_tox_jump_3_33_to_10uM": round(mean(jumps), 4),
                "median_tox_jump_3_33_to_10uM": round(median(jumps), 4),
            }
        # Pairwise head-to-head superiority & cytostatic-to-cytotoxic conversion
        iny05_le1 = [raw_curves[ncl]["INY-050-040"]["gi_le1uM"] for ncl in ncl_list]
        ipa_le1 = [raw_curves[ncl]["Ipatasertib"]["gi_le1uM"] for ncl in ncl_list]
        iny05_le3 = [raw_curves[ncl]["INY-050-040"]["gi_le3uM"] for ncl in ncl_list]
        ipa_le3 = [raw_curves[ncl]["Ipatasertib"]["gi_le3uM"] for ncl in ncl_list]

        beat_le1 = sum(1 for a, b in zip(iny05_le1, ipa_le1) if a > b)
        beat_le3 = sum(1 for a, b in zip(iny05_le3, ipa_le3) if a > b)
        t_le1, p_t_le1 = paired_t_test(iny05_le1, ipa_le1)
        t_le3, p_t_le3 = paired_t_test(iny05_le3, ipa_le3)

        conv_370nM = sum(
            1 for ncl in ncl_list
            if raw_curves[ncl]["Ipatasertib"]["gi_370nM"] <= 1.0 and raw_curves[ncl]["INY-050-040"]["gi_370nM"] > 1.0
        )
        conv_1_11uM = sum(
            1 for ncl in ncl_list
            if raw_curves[ncl]["Ipatasertib"]["gi_1_11uM"] <= 1.0 and raw_curves[ncl]["INY-050-040"]["gi_1_11uM"] > 1.0
        )
        conv_3_33uM = sum(
            1 for ncl in ncl_list
            if raw_curves[ncl]["Ipatasertib"]["gi_3_33uM"] <= 1.0 and raw_curves[ncl]["INY-050-040"]["gi_3_33uM"] > 1.0
        )
        rev_conv_3_33uM = sum(
            1 for ncl in ncl_list
            if raw_curves[ncl]["INY-050-040"]["gi_3_33uM"] <= 1.0 and raw_curves[ncl]["Ipatasertib"]["gi_3_33uM"] > 1.0
        )

        # Fisher exact test for cytotoxicity at 370 nM, 1.11 uM, 3.33 uM
        c_ipa_370 = sum(1 for ncl in ncl_list if raw_curves[ncl]["Ipatasertib"]["gi_370nM"] > 1.0)
        c_iny_370 = sum(1 for ncl in ncl_list if raw_curves[ncl]["INY-050-040"]["gi_370nM"] > 1.0)
        c_ipa_1 = sum(1 for ncl in ncl_list if raw_curves[ncl]["Ipatasertib"]["gi_1_11uM"] > 1.0)
        c_iny_1 = sum(1 for ncl in ncl_list if raw_curves[ncl]["INY-050-040"]["gi_1_11uM"] > 1.0)
        c_ipa_3 = sum(1 for ncl in ncl_list if raw_curves[ncl]["Ipatasertib"]["gi_3_33uM"] > 1.0)
        c_iny_3 = sum(1 for ncl in ncl_list if raw_curves[ncl]["INY-050-040"]["gi_3_33uM"] > 1.0)

        return {
            "n_cell_lines": n_tot,
            "per_drug": per_drug,
            "iny05040_gt_ipatasertib_le1_11uM": {
                "count": beat_le1,
                "pct": round(100.0 * beat_le1 / n_tot, 2),
                "binomial_p": exact_binomial_two_sided_p(beat_le1, n_tot),
                "paired_t": round(t_le1, 4),
                "paired_t_p": p_t_le1,
                "mean_delta_GI_le1_11uM": round(mean([a - b for a, b in zip(iny05_le1, ipa_le1)]), 4),
            },
            "iny05040_gt_ipatasertib_le3_33uM": {
                "count": beat_le3,
                "pct": round(100.0 * beat_le3 / n_tot, 2),
                "binomial_p": exact_binomial_two_sided_p(beat_le3, n_tot),
                "paired_t": round(t_le3, 4),
                "paired_t_p": p_t_le3,
                "mean_delta_GI_le3_33uM": round(mean([a - b for a, b in zip(iny05_le3, ipa_le3)]), 4),
            },
            "cytostatic_to_cytotoxic_conversion": {
                "at_370nM_count": conv_370nM,
                "at_370nM_fisher_p": fisher_exact_two_sided(c_iny_370, n_tot - c_iny_370, c_ipa_370, n_tot - c_ipa_370),
                "at_1_11uM_count": conv_1_11uM,
                "at_1_11uM_fisher_p": fisher_exact_two_sided(c_iny_1, n_tot - c_iny_1, c_ipa_1, n_tot - c_ipa_1),
                "at_3_33uM_count": conv_3_33uM,
                "at_3_33uM_reverse_count": rev_conv_3_33uM,
                "at_3_33uM_fisher_p": fisher_exact_two_sided(c_iny_3, n_tot - c_iny_3, c_ipa_3, n_tot - c_ipa_3),
            },
        }

    dose_summary_302 = summarize_dose_grid(all_302_ncls)
    dose_summary_288 = summarize_dose_grid(qc_288_ncls)

    # Also summarize AZ 288-line parametric pGI50 / GI100 / AUC table for direct continuity with Erickson et al.
    ipa_pgi = [az_288[ncl]["drugs"]["Ipatasertib"]["pGI50"] for ncl in qc_288_ncls]
    iny03_pgi = [az_288[ncl]["drugs"]["INY-03-041"]["pGI50"] for ncl in qc_288_ncls]
    iny05_pgi = [az_288[ncl]["drugs"]["INY-050-040"]["pGI50"] for ncl in qc_288_ncls]
    d_pgi_288 = [a - b for a, b in zip(iny05_pgi, ipa_pgi)]
    n_cens_ipa = sum(1 for ncl in qc_288_ncls if az_288[ncl]["drugs"]["Ipatasertib"]["GI50"] is None)
    n_cens_05 = sum(1 for ncl in qc_288_ncls if az_288[ncl]["drugs"]["INY-050-040"]["GI50"] is None)
    n_pgi_win = sum(1 for d in d_pgi_288 if d > 0)

    az_288_parametric = {
        "n_lines": len(qc_288_ncls),
        "mean_pGI50_ipatasertib": round(mean(ipa_pgi), 4),
        "mean_pGI50_iny03041": round(mean(iny03_pgi), 4),
        "mean_pGI50_iny05040": round(mean(iny05_pgi), 4),
        "mean_delta_pGI50": round(mean(d_pgi_288), 4),
        "geometric_mean_potency_fold_gain": round(10.0 ** mean(d_pgi_288), 2),
        "iny05040_gt_ipatasertib_pGI50_count": n_pgi_win,
        "iny05040_gt_ipatasertib_pGI50_pct": round(100.0 * n_pgi_win / len(qc_288_ncls), 2),
        "right_censored_GI50_gt_10uM_ipatasertib": n_cens_ipa,
        "right_censored_GI50_gt_10uM_iny05040": n_cens_05,
        "sole_exception_cell_line": next(
            az_288[ncl]["cell_line"] for ncl in qc_288_ncls if az_288[ncl]["drugs"]["INY-050-040"]["pGI50"] <= az_288[ncl]["drugs"]["Ipatasertib"]["pGI50"]
        ),
    }

    # Covariate & Confounder Audit (Doubling Time, E3 Ligase Machinery, ABCB1 Efflux) on 302-line clean sub-uM panel
    cov_audit = {}
    # Doubling time
    dt_pairs = [
        (
            doubling_time[ncl],
            raw_curves[ncl]["INY-050-040"]["gi_le1uM"] - raw_curves[ncl]["Ipatasertib"]["gi_le1uM"],
            raw_curves[ncl]["INY-050-040"]["gi_le1uM"],
            raw_curves[ncl]["Ipatasertib"]["gi_le1uM"],
        )
        for ncl in all_302_ncls
        if ncl in doubling_time
    ]
    r_dt_d, p_dt_d, n_dt = spearman_test([x[0] for x in dt_pairs], [x[1] for x in dt_pairs])
    r_dt_05, p_dt_05, _ = spearman_test([x[0] for x in dt_pairs], [x[2] for x in dt_pairs])
    r_dt_ip, p_dt_ip, _ = spearman_test([x[0] for x in dt_pairs], [x[3] for x in dt_pairs])
    # Also on 288-line Delta_pGI50
    dt_288 = [(az_288[ncl]["doubling_time_h"], az_288[ncl]["drugs"]["INY-050-040"]["pGI50"] - az_288[ncl]["drugs"]["Ipatasertib"]["pGI50"]) for ncl in qc_288_ncls if az_288[ncl]["doubling_time_h"] is not None]
    r_dt_pgi, p_dt_pgi, _ = spearman_test([x[0] for x in dt_288], [x[1] for x in dt_288])

    cov_audit["doubling_time_h"] = {
        "n": n_dt,
        "spearman_r_delta_GI_le1_11uM": round(r_dt_d, 4),
        "p_delta_GI_le1_11uM": p_dt_d,
        "spearman_r_iny05040_GI_le1_11uM": round(r_dt_05, 4),
        "p_iny05040": p_dt_05,
        "spearman_r_ipatasertib_GI_le1_11uM": round(r_dt_ip, 4),
        "p_ipatasertib": p_dt_ip,
        "spearman_r_delta_pGI50_288": round(r_dt_pgi, 4),
        "p_delta_pGI50_288": p_dt_pgi,
    }

    for gene_cov in ["ABCB1", "ABCG2", "ABCC1", "CRBN", "DDB1", "CUL4A", "CUL4B", "RBX1", "VHL"]:
        pts = []
        pts_pgi = []
        for ncl in all_302_ncls:
            did = alias_to_depmap.get(MANUAL_ALIASES.get(ncl, ncl))
            if did and did in tpm and gene_cov in tpm[did]:
                d1 = raw_curves[ncl]["INY-050-040"]["gi_le1uM"] - raw_curves[ncl]["Ipatasertib"]["gi_le1uM"]
                d3 = raw_curves[ncl]["INY-050-040"]["gi_le3uM"] - raw_curves[ncl]["Ipatasertib"]["gi_le3uM"]
                pts.append((tpm[did][gene_cov], d1, d3))
                if ncl in az_288:
                    pts_pgi.append((tpm[did][gene_cov], az_288[ncl]["drugs"]["INY-050-040"]["pGI50"] - az_288[ncl]["drugs"]["Ipatasertib"]["pGI50"]))
        r1, p1, n_g = spearman_test([x[0] for x in pts], [x[1] for x in pts])
        r3, p3, _ = spearman_test([x[0] for x in pts], [x[2] for x in pts])
        rpgi, ppgi, _ = spearman_test([x[0] for x in pts_pgi], [x[1] for x in pts_pgi])
        cov_audit[gene_cov] = {
            "n": n_g,
            "spearman_r_delta_GI_le1_11uM": round(r1, 4),
            "p_delta_GI_le1_11uM": p1,
            "spearman_r_delta_GI_le3_33uM": round(r3, 4),
            "p_delta_GI_le3_33uM": p3,
            "spearman_r_delta_pGI50_288": round(rpgi, 4),
            "p_delta_pGI50_288": ppgi,
        }

    # Build mapped AKT cell-line cohort with ABCB1-orthogonalized clean sub-uM modality advantage
    mapped_akt = []
    for ncl in all_302_ncls:
        did = alias_to_depmap.get(MANUAL_ALIASES.get(ncl, ncl))
        if did and did in tpm and "ABCB1" in tpm[did]:
            d1 = raw_curves[ncl]["INY-050-040"]["gi_le1uM"] - raw_curves[ncl]["Ipatasertib"]["gi_le1uM"]
            d3 = raw_curves[ncl]["INY-050-040"]["gi_le3uM"] - raw_curves[ncl]["Ipatasertib"]["gi_le3uM"]
            mapped_akt.append(
                {
                    "ncl": ncl,
                    "cell_line": az_288[ncl]["cell_line"] if ncl in az_288 else raw_cl_display[ncl],
                    "in_az_288_qc": ncl in az_288,
                    "depmap_id": did,
                    "lineage": depmap_lineage.get(did) or az_panel_tissue.get(ncl, "Other"),
                    "doubling_time_h": doubling_time.get(ncl),
                    "abcb1_tpm": tpm[did]["ABCB1"],
                    "crbn_tpm": tpm[did].get("CRBN"),
                    "delta_gi_le1uM": d1,
                    "delta_gi_le3uM": d3,
                    "ipa_gi_le1uM": raw_curves[ncl]["Ipatasertib"]["gi_le1uM"],
                    "iny03_gi_le1uM": raw_curves[ncl]["INY-03-041"]["gi_le1uM"],
                    "iny05_gi_le1uM": raw_curves[ncl]["INY-050-040"]["gi_le1uM"],
                    "ipa_gi_3_33uM": raw_curves[ncl]["Ipatasertib"]["gi_3_33uM"],
                    "iny05_gi_3_33uM": raw_curves[ncl]["INY-050-040"]["gi_3_33uM"],
                }
            )

    res_d1, abcb1_a1, abcb1_b1 = ols_residualize(
        [m["delta_gi_le1uM"] for m in mapped_akt],
        [m["abcb1_tpm"] for m in mapped_akt],
    )
    res_d3, _, abcb1_b3 = ols_residualize(
        [m["delta_gi_le3uM"] for m in mapped_akt],
        [m["abcb1_tpm"] for m in mapped_akt],
    )
    for idx, m in enumerate(mapped_akt):
        m["delta_gi_le1uM_orth"] = res_d1[idx]
        m["delta_gi_le3uM_orth"] = res_d3[idx]

    # Chronos CRISPR AKT1/2/3 genetic dependency alignment (Theorem 4.1)
    crispr_akt_rows = [
        m for m in mapped_akt
        if m["depmap_id"] in crispr and "AKT1" in crispr[m["depmap_id"]]
    ]
    pan_akt_dep = [
        max(
            -crispr[m["depmap_id"]].get("AKT1", 0.0),
            -crispr[m["depmap_id"]].get("AKT2", 0.0),
            -crispr[m["depmap_id"]].get("AKT3", 0.0),
        )
        for m in crispr_akt_rows
    ]
    akt1_dep = [-crispr[m["depmap_id"]]["AKT1"] for m in crispr_akt_rows]

    r_ipa_akt, p_ipa_akt, n_c_akt = spearman_test(pan_akt_dep, [m["ipa_gi_le1uM"] for m in crispr_akt_rows])
    r_03_akt, p_03_akt, _ = spearman_test(pan_akt_dep, [m["iny03_gi_le1uM"] for m in crispr_akt_rows])
    r_05_akt, p_05_akt, _ = spearman_test(pan_akt_dep, [m["iny05_gi_le1uM"] for m in crispr_akt_rows])
    r_d1_akt, p_d1_akt, _ = spearman_test(pan_akt_dep, [m["delta_gi_le1uM_orth"] for m in crispr_akt_rows])
    r_ipa_akt1, p_ipa_akt1, _ = spearman_test(akt1_dep, [m["ipa_gi_le1uM"] for m in crispr_akt_rows])
    r_05_akt1, p_05_akt1, _ = spearman_test(akt1_dep, [m["iny05_gi_le1uM"] for m in crispr_akt_rows])
    r_d1_akt1, p_d1_akt1, _ = spearman_test(akt1_dep, [m["delta_gi_le1uM_orth"] for m in crispr_akt_rows])

    # Paired bootstrap test for rho(INY-05-040, pan-AKT CRISPR) - rho(Ipatasertib, pan-AKT CRISPR)
    b_rng_c = random.Random(20261115)
    diff_rho_boot = []
    for _ in range(2000):
        b_i = [b_rng_c.randrange(n_c_akt) for _ in range(n_c_akt)]
        bx = [pan_akt_dep[i] for i in b_i]
        by05 = [crispr_akt_rows[i]["iny05_gi_le1uM"] for i in b_i]
        byip = [crispr_akt_rows[i]["ipa_gi_le1uM"] for i in b_i]
        diff_rho_boot.append(spearman_test(bx, by05)[0] - spearman_test(bx, byip)[0])
    p_boot_akt_gain = 2.0 * min(
        sum(1 for v in diff_rho_boot if v <= 0) / 2000.0,
        sum(1 for v in diff_rho_boot if v >= 0) / 2000.0,
    )

    akt_crispr_alignment = {
        "n_cell_lines": n_c_akt,
        "ipatasertib_vs_max_AKT123_spearman_r": round(r_ipa_akt, 4),
        "ipatasertib_vs_max_AKT123_p": p_ipa_akt,
        "iny03041_vs_max_AKT123_spearman_r": round(r_03_akt, 4),
        "iny03041_vs_max_AKT123_p": p_03_akt,
        "iny05040_vs_max_AKT123_spearman_r": round(r_05_akt, 4),
        "iny05040_vs_max_AKT123_p": p_05_akt,
        "delta_GI_le1uM_orth_vs_max_AKT123_spearman_r": round(r_d1_akt, 4),
        "delta_GI_le1uM_orth_vs_max_AKT123_p": p_d1_akt,
        "ipatasertib_vs_AKT1_spearman_r": round(r_ipa_akt1, 4),
        "iny05040_vs_AKT1_spearman_r": round(r_05_akt1, 4),
        "delta_GI_le1uM_orth_vs_AKT1_spearman_r": round(r_d1_akt1, 4),
        "delta_GI_le1uM_orth_vs_AKT1_p": p_d1_akt1,
        "iny05040_minus_ipatasertib_rho_gain": round(r_05_akt - r_ipa_akt, 4),
        "iny05040_minus_ipatasertib_rho_ci95": [round(quantile(diff_rho_boot, 0.025), 4), round(quantile(diff_rho_boot, 0.975), 4)],
        "iny05040_minus_ipatasertib_boot_p": max(0.0005, round(p_boot_akt_gain, 4)),
    }

    # Genotype Stratification (PI3K/PTEN/AKT1 vs RAS/RAF vs Double vs Triple WT) on Clean Sub-uM & <=3.33uM Windows
    geno_groups = {"PI3K_PTEN_AKT_mut": [], "RAS_RAF_mut_only": [], "Double_mut": [], "Triple_WT": []}
    for m in mapped_akt:
        did = m["depmap_id"]
        if did not in hotspot:
            continue
        hs = hotspot.get(did, set())
        dm = damaging.get(did, set())
        pi3k_on = ("PIK3CA" in hs) or ("AKT1" in hs) or ("PTEN" in hs) or ("PTEN" in dm) or ("PIK3R1" in dm)
        ras_on = ("KRAS" in hs) or ("NRAS" in hs) or ("HRAS" in hs) or ("BRAF" in hs)
        g_key = (
            "Double_mut"
            if (pi3k_on and ras_on)
            else ("PI3K_PTEN_AKT_mut" if pi3k_on else ("RAS_RAF_mut_only" if ras_on else "Triple_WT"))
        )
        m["genotype_class"] = g_key
        geno_groups[g_key].append(m)

    genotype_summary = {}
    for g_key, rows_g in geno_groups.items():
        ng = len(rows_g)
        if ng == 0:
            continue
        ipa_cyto3 = sum(1 for r in rows_g if r["ipa_gi_3_33uM"] > 1.0)
        iny_cyto3 = sum(1 for r in rows_g if r["iny05_gi_3_33uM"] > 1.0)
        ipa_gi50_1 = sum(1 for r in rows_g if raw_curves[r["ncl"]]["Ipatasertib"]["gi_1_11uM"] >= 0.5)
        iny_gi50_1 = sum(1 for r in rows_g if raw_curves[r["ncl"]]["INY-050-040"]["gi_1_11uM"] >= 0.5)
        genotype_summary[g_key] = {
            "n": ng,
            "mean_ipa_GI_le1_11uM": round(mean([r["ipa_gi_le1uM"] for r in rows_g]), 4),
            "mean_iny05_GI_le1_11uM": round(mean([r["iny05_gi_le1uM"] for r in rows_g]), 4),
            "mean_delta_GI_le1_11uM": round(mean([r["delta_gi_le1uM"] for r in rows_g]), 4),
            "mean_delta_GI_le1_11uM_orth": round(mean([r["delta_gi_le1uM_orth"] for r in rows_g]), 4),
            "pct_GI50_at_1_11uM_ipa": round(100.0 * ipa_gi50_1 / ng, 1),
            "pct_GI50_at_1_11uM_iny05": round(100.0 * iny_gi50_1 / ng, 1),
            "pct_cytotoxic_at_3_33uM_ipa": round(100.0 * ipa_cyto3 / ng, 1),
            "pct_cytotoxic_at_3_33uM_iny05": round(100.0 * iny_cyto3 / ng, 1),
        }

    # Unbiased CCLE RPPA Phosphoproteomic Biomarker Screen (non-Caution validated antibodies, BH-FDR)
    all_rppa_abs = sorted(ab for ab in next(iter(rppa.values())).keys() if "Caution" not in ab)
    rppa_raw_results = []
    for ab in all_rppa_abs:
        xs, y1, y3, y05, yip = [], [], [], [], []
        for m in mapped_akt:
            did = m["depmap_id"]
            if did in rppa and ab in rppa[did]:
                xs.append(rppa[did][ab])
                y1.append(m["delta_gi_le1uM_orth"])
                y3.append(m["delta_gi_le3uM_orth"])
                y05.append(m["iny05_gi_le1uM"])
                yip.append(m["ipa_gi_le1uM"])
        if len(xs) >= 150:
            r1, p1, n_ab = spearman_test(xs, y1)
            r3, p3, _ = spearman_test(xs, y3)
            r05, _, _ = spearman_test(xs, y05)
            rip, _, _ = spearman_test(xs, yip)
            rppa_raw_results.append(
                {
                    "antibody": ab,
                    "n": n_ab,
                    "spearman_r_le1_11uM_orth": round(r1, 4),
                    "p_le1_11uM_orth": p1,
                    "spearman_r_le3_33uM_orth": round(r3, 4),
                    "p_le3_33uM_orth": p3,
                    "spearman_r_iny05_raw": round(r05, 4),
                    "spearman_r_ipa_raw": round(rip, 4),
                }
            )
    q_rppa_1 = bh_fdr([x["p_le1_11uM_orth"] for x in rppa_raw_results])
    q_rppa_3 = bh_fdr([x["p_le3_33uM_orth"] for x in rppa_raw_results])
    for idx, x in enumerate(rppa_raw_results):
        x["bh_fdr_le1_11uM"] = q_rppa_1[idx]
        x["bh_fdr_le3_33uM"] = q_rppa_3[idx]
    rppa_raw_results.sort(key=lambda x: x["p_le1_11uM_orth"])

    # Cross-Platform MS Proteomics Discovery & Replication (Sanger ProCan DIA-MS AND Broad CCLE TMT-MS)
    procan_genes = set()
    for d in procan.values():
        procan_genes.update(d.keys())
    ccle_ms_genes = set()
    for d in ccle_ms.values():
        ccle_ms_genes.update(d.keys())
    shared_ms_genes = sorted(procan_genes & ccle_ms_genes)

    dual_ms_all = []
    for g in shared_ms_genes:
        xp, yp1, yp3 = [], [], []
        xc, yc1, yc3 = [], [], []
        for m in mapped_akt:
            did = m["depmap_id"]
            if did in procan and g in procan[did]:
                xp.append(procan[did][g])
                yp1.append(m["delta_gi_le1uM_orth"])
                yp3.append(m["delta_gi_le3uM_orth"])
            if did in ccle_ms and g in ccle_ms[did]:
                xc.append(ccle_ms[did][g])
                yc1.append(m["delta_gi_le1uM_orth"])
                yc3.append(m["delta_gi_le3uM_orth"])
        if len(xp) >= 100 and len(xc) >= 90:
            rp, pp, np_ = spearman_test(xp, yp1)
            rc, pc, nc_ = spearman_test(xc, yc1)
            rp3, pp3, _ = spearman_test(xp, yp3)
            rc3, pc3, _ = spearman_test(xc, yc3)
            z_meta, p_meta = stouffer_meta_p(rp, pp, np_, rc, pc, nc_)
            dual_ms_all.append(
                {
                    "gene": g,
                    "procan_n": np_,
                    "procan_r_le1uM": round(rp, 4),
                    "procan_p_le1uM": pp,
                    "procan_r_le3uM": round(rp3, 4),
                    "ccle_tmt_n": nc_,
                    "ccle_tmt_r_le1uM": round(rc, 4),
                    "ccle_tmt_p_le1uM": pc,
                    "ccle_tmt_r_le3uM": round(rc3, 4),
                    "same_sign": (rp * rc) > 0,
                    "both_p_lt_0_05": ((rp * rc) > 0) and (pp < 0.05) and (pc < 0.05),
                    "stouffer_z": round(z_meta, 4),
                    "stouffer_meta_p": p_meta,
                }
            )

    q_meta = bh_fdr([x["stouffer_meta_p"] for x in dual_ms_all])
    for idx, x in enumerate(dual_ms_all):
        x["stouffer_bh_fdr"] = q_meta[idx]
    dual_ms_all.sort(key=lambda x: x["stouffer_meta_p"])
    replicated_dual_ms = [x for x in dual_ms_all if x["both_p_lt_0_05"]]
    replicated_dual_ms_fdr05 = [x for x in replicated_dual_ms if x["stouffer_bh_fdr"] < 0.05]

    # ==========================================================================
    # Leak-Free Stratified 5-Fold Nested Ridge Cross-Validation (Models 0, 1, 2, 2b)
    # ==========================================================================
    print("Running leak-free stratified 5-fold nested Ridge CV (20 repeats + 1,000 bootstrap CIs)...")
    # Restrict to major lineages (>=8 lines -> own dummy, smaller -> 'Other') for clean one-hot encoding
    lin_counts = {}
    for m in mapped_akt:
        lin_counts[m["lineage"]] = lin_counts.get(m["lineage"], 0) + 1
    major_lineages = sorted(k for k, c in lin_counts.items() if c >= 8)

    y_cv_cont = [m["delta_gi_le1uM"] for m in mapped_akt]
    y_cv_bin = [1 if (m["ipa_gi_3_33uM"] <= 1.0 and m["iny05_gi_3_33uM"] > 1.0) else 0 for m in mapped_akt]
    cv_strata = [m["lineage"] if m["lineage"] in major_lineages else "Other" for m in mapped_akt]

    X_lin, X_geno, X_pk, X_sig_pre = [], [], [], []
    # Strictly pre-Step-2C canonical RPPA antibodies (Theorem 1 AKT/mTOR/FOXO/Apoptosis axis)
    PRE_STEP2C_RPPA = [
        ab for ab in [
            "Akt_pT308", "Akt_pS473", "Akt", "GSK3-alpha-beta_pS21_S9", "PRAS40_pT246",
            "Tuberin_pT1462", "S6_pS235_S236", "4E-BP1_pT37_T46", "FoxO3a_pS318_S321",
            "Bim", "Bad_pS112", "PTEN", "p27_pT198",
        ]
        if ab in all_rppa_abs
    ]
    # Strictly pre-Step-2C canonical Theorem 1/2b PP2A + Step 2B SREBP/sterol/JNK/apoptosis proteins
    PRE_STEP2C_PROTS = [
        "PPP2CA", "PPP2R1A", "PPP2R2A", "ENSA", "PHLPP1",
        "SQLE", "MSMO1", "HMGCS1", "LSS", "MAPK8", "CDKN1B", "PARP1",
    ]

    for m in mapped_akt:
        did = m["depmap_id"]
        hs = hotspot.get(did, set())
        dm = damaging.get(did, set())
        pi3k_f = 1.0 if (("PIK3CA" in hs) or ("AKT1" in hs) or ("PTEN" in hs) or ("PTEN" in dm) or ("PIK3R1" in dm)) else 0.0
        ras_f = 1.0 if (("KRAS" in hs) or ("NRAS" in hs) or ("HRAS" in hs) or ("BRAF" in hs)) else 0.0
        lin_oh = [1.0 if m["lineage"] == lk else 0.0 for lk in major_lineages]

        X_lin.append(lin_oh)
        X_geno.append([m["doubling_time_h"], pi3k_f, ras_f])
        X_pk.append([
            tpm[did].get("ABCB1"),
            tpm[did].get("ABCG2"),
            tpm[did].get("CRBN"),
            tpm[did].get("DDB1"),
            tpm[did].get("CUL4A"),
            tpm[did].get("VHL"),
        ])
        r_d = rppa.get(did, {})
        p_d = procan.get(did, {})
        has_rppa = 1.0 if did in rppa else 0.0
        has_procan = 1.0 if did in procan else 0.0
        X_sig_pre.append(
            [has_rppa, has_procan]
            + [r_d.get(ab) for ab in PRE_STEP2C_RPPA]
            + [p_d.get(g) for g in PRE_STEP2C_PROTS]
            + [tpm[did].get(g) for g in PRE_STEP2C_PROTS]
        )

    # Unbiased candidate omics pool (all non-Caution RPPA + ProCan proteins observed in >=150 mapped lines)
    # for Model 2B strictly inside-fold feature selection (never touches test fold!)
    cand_procan_genes = [
        g for g in shared_ms_genes
        if sum(1 for m in mapped_akt if m["depmap_id"] in procan and g in procan[m["depmap_id"]]) >= 150
    ]
    cand_names = [f"RPPA:{ab}" for ab in all_rppa_abs] + [f"ProCan:{g}" for g in cand_procan_genes]
    cand_mat = []
    for m in mapped_akt:
        did = m["depmap_id"]
        r_d = rppa.get(did, {})
        p_d = procan.get(did, {})
        cand_mat.append([r_d.get(ab) for ab in all_rppa_abs] + [p_d.get(g) for g in cand_procan_genes])

    # Primary Molecular Hierarchy (Genotype+DT -> +Efflux/E3 -> +Pre-2C Pathway -> +Inside-Fold Multi-Omics)
    cv_m0 = run_block_ridge_nested_cv([X_geno], y_cv_cont, y_cv_bin, cv_strata)
    cv_m1 = run_block_ridge_nested_cv([X_geno, X_pk], y_cv_cont, y_cv_bin, cv_strata)
    cv_m2a = run_block_ridge_nested_cv([X_geno, X_pk, X_sig_pre], y_cv_cont, y_cv_bin, cv_strata)
    cv_m2b = run_block_ridge_nested_cv(
        [X_geno, X_pk], y_cv_cont, y_cv_bin, cv_strata,
        candidate_pool=(cand_names, cand_mat), top_k_candidates=15,
    )

    comp_m1_vs_m0 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_m0, cv_m1)
    comp_m2a_vs_m1 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_m1, cv_m2a)
    comp_m2a_vs_m0 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_m0, cv_m2a)
    comp_m2b_vs_m1 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_m1, cv_m2b)
    comp_m2b_vs_m0 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_m0, cv_m2b)

    # Sensitivity Check WITH Tissue-of-Origin Lineage Dummies Included
    cv_l0 = run_block_ridge_nested_cv([X_lin, X_geno], y_cv_cont, y_cv_bin, cv_strata)
    cv_l1 = run_block_ridge_nested_cv([X_lin, X_geno, X_pk], y_cv_cont, y_cv_bin, cv_strata)
    cv_l2a = run_block_ridge_nested_cv([X_lin, X_geno, X_pk, X_sig_pre], y_cv_cont, y_cv_bin, cv_strata)
    cv_l2b = run_block_ridge_nested_cv(
        [X_lin, X_geno, X_pk], y_cv_cont, y_cv_bin, cv_strata,
        candidate_pool=(cand_names, cand_mat), top_k_candidates=15,
    )
    comp_l2b_vs_l0 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_l0, cv_l2b)
    comp_l2b_vs_l1 = paired_bootstrap_delta(y_cv_cont, y_cv_bin, cv_l1, cv_l2b)

    # Store OOS predictions per cell line before stripping private arrays
    for idx, m in enumerate(mapped_akt):
        m["oos_pred_m0"] = cv_m0["_oos_preds_cont"][idx]
        m["oos_pred_m1"] = cv_m1["_oos_preds_cont"][idx]
        m["oos_pred_m2a"] = cv_m2a["_oos_preds_cont"][idx]
        m["oos_pred_m2"] = cv_m2b["_oos_preds_cont"][idx]

    for d_cv in (cv_m0, cv_m1, cv_m2a, cv_m2b, cv_l0, cv_l1, cv_l2a, cv_l2b):
        del d_cv["_oos_preds_cont"]
        del d_cv["_oos_preds_bin"]

    # ==========================================================================
    # PILLAR 2: Pan-Kinome PRISM x Chronos CRISPR x Dual MS Proteomics Atlas
    # ==========================================================================
    print("Running Pillar 2: Strict 285-Drug Pan-Kinome Concordance Atlas & Modality Class Contrasts...")
    sec_auc = {}
    sec_meta = {}
    sec_screens = {}
    with gzip.open(os.path.join(DATA_DIR, "prism_20q2", "secondary_curve_params.csv.gz"), "rt", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            nm = (row.get("name") or "").strip()
            did = (row.get("depmap_id") or "").strip()
            auc_s = (row.get("auc") or "").strip()
            scr = (row.get("screen_id") or "").strip()
            if not nm or not did or not auc_s or auc_s == "NA":
                continue
            try:
                auc = float(auc_s)
            except ValueError:
                continue
            k = nm.lower()
            sec_meta.setdefault(k, (nm, row.get("moa", ""), row.get("target", "")))
            sec_screens.setdefault(k, set()).add(scr)
            sec_auc.setdefault(k, {}).setdefault(did, []).append(auc)
    for k, dmap in sec_auc.items():
        for did, vs in list(dmap.items()):
            dmap[did] = mean(vs)

    # Load PRISM Primary log2FC for RAF hyper-proliferation surge validation
    prim_trt = {}
    with open(os.path.join(DATA_DIR, "prism_20q2", "primary_treatment_info.csv"), encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            nm = (row.get("name") or "").strip()
            cn = (row.get("column_name") or "").strip()
            if nm and cn:
                prim_trt[cn] = nm.lower()
    wanted_prim = {"dabrafenib", "vemurafenib", "lgx818", "plx-4720", "tak-632", "az-628", "raf265", "sorafenib"}
    prim_lfc = {}
    with open(os.path.join(DATA_DIR, "prism_20q2", "primary_logfc.csv"), encoding="utf-8-sig") as f:
        r = csv.reader(f)
        hdr = next(r)
        col_map = {i: prim_trt[h] for i, h in enumerate(hdr[1:], 1) if h in prim_trt and prim_trt[h] in wanted_prim}
        for row in r:
            did = row[0]
            for i, k in col_map.items():
                v = row[i]
                if v and v != "NA":
                    prim_lfc.setdefault(k, {}).setdefault(did, []).append(float(v))
    for k, dmap in prim_lfc.items():
        for did, vs in list(dmap.items()):
            dmap[did] = mean(vs)

    # Classify kinases into functional structural classes for stoichiometric stratification
    SINGLE_AXIS_ONCOGENE_RTK_LIPID = {
        "EGFR", "ERBB2", "ERBB3", "ERBB4", "FGFR1", "FGFR2", "FGFR3", "FGFR4",
        "ALK", "MET", "RET", "ROS1", "KIT", "PDGFRA", "PDGFRB", "FLT3",
        "PIK3CA", "PIK3CB", "PIK3CD", "PIK3CG", "ABL1", "BTK",
    }
    MULTIDOMAIN_SCAFFOLD_NONCAT = {
        "PTK2", "PTK6", "IGF1R", "INSR", "GSK3A", "GSK3B", "SYK", "ZAP70",
        "MAPK8", "MAPK9", "MAPK10", "MAPK14", "SRC", "YES1", "FYN", "LCK", "LYN",
        "JAK1", "JAK2", "JAK3", "TYK2", "IRAK1", "IRAK4", "RIPK1", "RIPK2", "TRIB2",
    }

    kinome_atlas = []
    for k, (nm, moa, tgt) in sec_meta.items():
        ml = (moa or "").lower()
        if "agonist" in ml or "activator" in ml or "stimulant" in ml:
            continue
        if "inhibitor" not in ml and "antagonist" not in ml:
            continue
        tgts = [g.strip() for g in (tgt or "").split(",") if g.strip()]
        if not (1 <= len(tgts) <= 5):
            continue
        kinase_tgts = [g for g in tgts if STRICT_KINASE_PATTERNS.match(g)]
        if len(kinase_tgts) != len(tgts):
            continue  # 100% pure HGNC human kinase targets
        dmap = sec_auc[k]
        if len(dmap) < 200:
            continue

        xs_max, ys_max = [], []
        for did, auc in dmap.items():
            if did in crispr:
                vals = [-crispr[did][g] for g in kinase_tgts if g in crispr[did]]
                if vals:
                    xs_max.append(1.0 - auc)
                    ys_max.append(max(vals))
        if len(xs_max) < 200:
            continue
        r_max, p_max, n_max = spearman_test(xs_max, ys_max)

        best_r, best_g, best_p, best_n = -2.0, kinase_tgts[0], 1.0, 0
        for g in kinase_tgts:
            xs, ys = [], []
            for did, auc in dmap.items():
                if did in crispr and g in crispr[did]:
                    xs.append(1.0 - auc)
                    ys.append(-crispr[did][g])
            if len(xs) >= 200:
                rg, pg, ng = spearman_test(xs, ys)
                if rg > best_r:
                    best_r, best_g, best_p, best_n = rg, g, pg, ng

        aucs_all = list(dmap.values())
        frac_gt_1 = sum(1 for a in aucs_all if a > 1.0) / len(aucs_all)

        if best_g in SINGLE_AXIS_ONCOGENE_RTK_LIPID:
            k_class = "SingleAxis_Catalytic_RTK_Lipid"
        elif best_g in MULTIDOMAIN_SCAFFOLD_NONCAT:
            k_class = "MultiDomain_Scaffold_Hub"
        else:
            k_class = "CellCycle_MAPK_SerThr_Other"

        kinome_atlas.append(
            {
                "drug": nm,
                "primary_kinase": best_g,
                "annotated_kinases": ",".join(kinase_tgts),
                "n_targets": len(kinase_tgts),
                "moa": moa,
                "kinase_structural_class": k_class,
                "n_lines": best_n,
                "spearman_r_best_target": round(best_r, 4),
                "p_best_target": best_p,
                "spearman_r_max_paralog": round(r_max, 4),
                "p_max_paralog": p_max,
                "mean_viability_auc": round(mean(aucs_all), 4),
                "pct_auc_gt_1_hyperviability": round(100.0 * frac_gt_1, 2),
            }
        )

    q_kin_best = bh_fdr([x["p_best_target"] for x in kinome_atlas])
    q_kin_max = bh_fdr([x["p_max_paralog"] for x in kinome_atlas])
    for idx, x in enumerate(kinome_atlas):
        x["bh_fdr_best_target"] = q_kin_best[idx]
        x["bh_fdr_max_paralog"] = q_kin_max[idx]
    kinome_atlas.sort(key=lambda x: x["spearman_r_best_target"], reverse=True)

    rs_best = [x["spearman_r_best_target"] for x in kinome_atlas]
    rs_max = [x["spearman_r_max_paralog"] for x in kinome_atlas]
    r_single = [x["spearman_r_best_target"] for x in kinome_atlas if x["kinase_structural_class"] == "SingleAxis_Catalytic_RTK_Lipid"]
    r_scaff = [x["spearman_r_best_target"] for x in kinome_atlas if x["kinase_structural_class"] == "MultiDomain_Scaffold_Hub"]
    t_cls, p_cls = welch_t_test(r_single, r_scaff)

    kinome_summary = {
        "n_pure_kinase_inhibitors": len(kinome_atlas),
        "n_unique_primary_kinases": len(set(x["primary_kinase"] for x in kinome_atlas)),
        "median_spearman_r_best_target": round(median(rs_best), 4),
        "iqr_spearman_r_best_target": [round(quantile(rs_best, 0.25), 4), round(quantile(rs_best, 0.75), 4)],
        "median_spearman_r_max_paralog": round(median(rs_max), 4),
        "n_sig_positive_p05": sum(1 for x in kinome_atlas if x["spearman_r_best_target"] > 0 and x["p_best_target"] < 0.05),
        "pct_sig_positive_p05": round(100.0 * sum(1 for x in kinome_atlas if x["spearman_r_best_target"] > 0 and x["p_best_target"] < 0.05) / len(kinome_atlas), 2),
        "n_sig_positive_fdr05": sum(1 for x in kinome_atlas if x["spearman_r_best_target"] > 0 and x["bh_fdr_best_target"] < 0.05),
        "pct_sig_positive_fdr05": round(100.0 * sum(1 for x in kinome_atlas if x["spearman_r_best_target"] > 0 and x["bh_fdr_best_target"] < 0.05) / len(kinome_atlas), 2),
        "n_weak_or_discordant_r_lt_0_15": sum(1 for x in kinome_atlas if x["spearman_r_best_target"] < 0.15),
        "pct_weak_or_discordant_r_lt_0_15": round(100.0 * sum(1 for x in kinome_atlas if x["spearman_r_best_target"] < 0.15) / len(kinome_atlas), 2),
        "n_negative_r_lt_0": sum(1 for x in kinome_atlas if x["spearman_r_best_target"] < 0.0),
        "pct_negative_r_lt_0": round(100.0 * sum(1 for x in kinome_atlas if x["spearman_r_best_target"] < 0.0) / len(kinome_atlas), 2),
        "structural_class_comparison": {
            "single_axis_catalytic_n": len(r_single),
            "single_axis_median_r": round(median(r_single), 4),
            "single_axis_mean_r": round(mean(r_single), 4),
            "multidomain_scaffold_n": len(r_scaff),
            "multidomain_scaffold_median_r": round(median(r_scaff), 4),
            "multidomain_scaffold_mean_r": round(mean(r_scaff), 4),
            "welch_t": round(t_cls, 4),
            "welch_p": p_cls,
        },
        "top_10_concordant": kinome_atlas[:10],
        "bottom_10_discordant": kinome_atlas[-10:],
    }

    # ==========================================================================
    # Modality Class Contrasts (RAF Dimer Paradox, mTOR FRB vs Catalytic, CDK6/CDK4 Ratio)
    # ==========================================================================
    modality_rows = []

    # Class A: RAF Monomer-Selective vs Type-II Pan-RAF Dimer Inhibitors
    raf_summary = {}
    for drug, m_type in [
        ("dabrafenib", "Monomer_Selective_TypeI_5"),
        ("vemurafenib", "Monomer_Selective_TypeI_5"),
        ("lgx818", "Monomer_Selective_TypeI_5"),
        ("plx-4720", "Monomer_Selective_Tool"),
        ("tak-632", "PanRAF_TypeII_Dimer"),
        ("az-628", "PanRAF_TypeII_Dimer"),
        ("raf265", "PanRAF_TypeII_Dimer"),
        ("sorafenib", "MultiKinase_TypeII_RAF"),
    ]:
        if drug not in sec_auc:
            continue
        dmap = sec_auc[drug]
        lmap = prim_lfc.get(drug, {})
        bm_auc, rm_auc, wm_auc = [], [], []
        bm_lfc, rm_lfc, wm_lfc = [], [], []
        for did, auc in dmap.items():
            if did not in hotspot:
                continue
            hs = hotspot[did]
            if "BRAF" in hs:
                bm_auc.append(auc)
                if did in lmap:
                    bm_lfc.append(lmap[did])
            elif "KRAS" in hs or "NRAS" in hs or "HRAS" in hs:
                rm_auc.append(auc)
                if did in lmap:
                    rm_lfc.append(lmap[did])
            else:
                wm_auc.append(auc)
                if did in lmap:
                    wm_lfc.append(lmap[did])
        t_ras_vs_braf, p_ras_vs_braf = welch_t_test(rm_auc, bm_auc)
        entry = {
            "drug": drug,
            "modality_class": m_type,
            "screens": sorted(sec_screens[drug]),
            "braf_mut_n": len(bm_auc),
            "braf_mut_mean_auc": round(mean(bm_auc), 4),
            "braf_mut_mean_lfc": round(mean(bm_lfc), 4) if bm_lfc else None,
            "ras_mut_n": len(rm_auc),
            "ras_mut_mean_auc": round(mean(rm_auc), 4),
            "ras_mut_pct_auc_gt_1_surge": round(100.0 * sum(1 for a in rm_auc if a > 1.0) / max(1, len(rm_auc)), 2),
            "ras_mut_mean_lfc": round(mean(rm_lfc), 4) if rm_lfc else None,
            "ras_mut_pct_lfc_gt_0_surge": round(100.0 * sum(1 for v in rm_lfc if v > 0.0) / max(1, len(rm_lfc)), 2) if rm_lfc else None,
            "wt_n": len(wm_auc),
            "wt_mean_auc": round(mean(wm_auc), 4),
            "wt_pct_auc_gt_1_surge": round(100.0 * sum(1 for a in wm_auc if a > 1.0) / max(1, len(wm_auc)), 2),
            "welch_t_ras_vs_braf_auc": round(t_ras_vs_braf, 4),
            "welch_p_ras_vs_braf_auc": p_ras_vs_braf,
        }
        raf_summary[drug] = entry
        modality_rows.append(
            {
                "system": "RAF_Dimer_Transactivation",
                "agent": drug,
                "modality": m_type,
                "metric_1_name": "BRAF_mut_mean_AUC",
                "metric_1_val": entry["braf_mut_mean_auc"],
                "metric_2_name": "RAS_mut_mean_AUC",
                "metric_2_val": entry["ras_mut_mean_auc"],
                "metric_3_name": "RAS_mut_pct_AUC_gt_1_surge",
                "metric_3_val": entry["ras_mut_pct_auc_gt_1_surge"],
                "p_value": p_ras_vs_braf,
                "n": len(bm_auc) + len(rm_auc),
            }
        )

    # Direct head-to-head RAS-mutant hyper-viability comparison: Vemurafenib/LGX818 vs Pan-RAF Type-II dimer AZ-628 & TAK-632
    vem_ras = [sec_auc["vemurafenib"][d] for d in sec_auc["vemurafenib"] if d in hotspot and "BRAF" not in hotspot[d] and ({"KRAS", "NRAS", "HRAS"} & hotspot[d])]
    lgx_ras = [sec_auc["lgx818"][d] for d in sec_auc["lgx818"] if d in hotspot and "BRAF" not in hotspot[d] and ({"KRAS", "NRAS", "HRAS"} & hotspot[d])]
    az628_ras = [sec_auc["az-628"][d] for d in sec_auc["az-628"] if d in hotspot and "BRAF" not in hotspot[d] and ({"KRAS", "NRAS", "HRAS"} & hotspot[d])]
    tak_ras = [sec_auc["tak-632"][d] for d in sec_auc["tak-632"] if d in hotspot and "BRAF" not in hotspot[d] and ({"KRAS", "NRAS", "HRAS"} & hotspot[d])]
    raf_summary["vemurafenib_vs_az628_ras_mut_welch"] = {
        "t": round(welch_t_test(vem_ras, az628_ras)[0], 4),
        "p": welch_t_test(vem_ras, az628_ras)[1],
    }
    raf_summary["lgx818_vs_az628_ras_mut_welch"] = {
        "t": round(welch_t_test(lgx_ras, az628_ras)[0], 4),
        "p": welch_t_test(lgx_ras, az628_ras)[1],
    }
    raf_summary["vemurafenib_vs_tak632_ras_mut_welch"] = {
        "t": round(welch_t_test(vem_ras, tak_ras)[0], 4),
        "p": welch_t_test(vem_ras, tak_ras)[1],
    }

    # Class B: mTOR Allosteric FRB-Domain Rapalogs vs ATP-Competitive Catalytic mTORC1/2 Inhibitors
    mtor_summary = {}
    for drug, m_type in [
        ("everolimus", "Allosteric_FRB_Rapalog"),
        ("temsirolimus", "Allosteric_FRB_Rapalog"),
        ("sirolimus", "Allosteric_FRB_Rapalog"),
        ("deforolimus", "Allosteric_FRB_Rapalog"),
        ("azd2014", "Catalytic_ATP_mTORC1_2"),
        ("pp242", "Catalytic_ATP_mTORC1_2"),
        ("azd8055", "Catalytic_ATP_mTORC1_2"),
        ("osi-027", "Catalytic_ATP_mTORC1_2"),
        ("mln0128", "Catalytic_ATP_mTORC1_2"),
    ]:
        if drug not in sec_auc:
            continue
        dmap = sec_auc[drug]
        x_s, y_rpt, y_ric, y_mtor = [], [], [], []
        x_s6, y_s6 = [], []
        for did, auc in dmap.items():
            sens = 1.0 - auc
            if did in crispr and "RPTOR" in crispr[did] and "RICTOR" in crispr[did] and "MTOR" in crispr[did]:
                x_s.append(sens)
                y_rpt.append(-crispr[did]["RPTOR"])
                y_ric.append(-crispr[did]["RICTOR"])
                y_mtor.append(-crispr[did]["MTOR"])
            if did in rppa and "S6_pS235_S236" in rppa[did]:
                x_s6.append(sens)
                y_s6.append(rppa[did]["S6_pS235_S236"])
        r_rpt, p_rpt, n_m = spearman_test(x_s, y_rpt)
        r_ric, p_ric, _ = spearman_test(x_s, y_ric)
        r_mt, p_mt, _ = spearman_test(x_s, y_mtor)
        r_s6, p_s6, _ = spearman_test(x_s6, y_s6)
        entry = {
            "drug": drug,
            "modality_class": m_type,
            "n_crispr": n_m,
            "spearman_r_RPTOR_crispr": round(r_rpt, 4),
            "p_RPTOR_crispr": p_rpt,
            "spearman_r_RICTOR_crispr": round(r_ric, 4),
            "p_RICTOR_crispr": p_ric,
            "spearman_r_MTOR_crispr": round(r_mt, 4),
            "spearman_r_RPPA_S6_pS235_S236": round(r_s6, 4),
            "p_RPPA_S6": p_s6,
        }
        mtor_summary[drug] = entry
        modality_rows.append(
            {
                "system": "mTOR_Branched_Allostery",
                "agent": drug,
                "modality": m_type,
                "metric_1_name": "r_RPTOR_CRISPR",
                "metric_1_val": entry["spearman_r_RPTOR_crispr"],
                "metric_2_name": "r_RICTOR_CRISPR",
                "metric_2_val": entry["spearman_r_RICTOR_crispr"],
                "metric_3_name": "r_RPPA_S6_pS235",
                "metric_3_val": entry["spearman_r_RPPA_S6_pS235_S236"],
                "p_value": p_rpt,
                "n": n_m,
            }
        )

    # Class C: CDK4/6 Paralog Stoichiometry vs CDKN2A (p16) Dual Cell-Cycle Bypass across ProCan & CCLE TMT
    cdk_summary = {}
    for drug in ["palbociclib", "ribociclib", "abemaciclib"]:
        if drug not in sec_auc:
            continue
        dmap = sec_auc[drug]
        drug_entry = {}
        for cohort_lbl, pmat in [("procan_dia_ms", procan), ("ccle_tmt_ms", ccle_ms)]:
            # 1) log2(CDK6 / CDK4) protein ratio vs (CDK6 CRISPR - Drug sensitivity) in RB1-intact cells
            x_rat, y_disc6, y_cdk6_c, y_drug_s = [], [], [], []
            for did, auc in dmap.items():
                if "RB1" in damaging.get(did, set()):
                    continue
                if did in pmat and "CDK6" in pmat[did] and "CDK4" in pmat[did] and did in crispr and "CDK6" in crispr[did]:
                    rat = pmat[did]["CDK6"] - pmat[did]["CDK4"]
                    s_d = 1.0 - auc
                    s_c6 = -crispr[did]["CDK6"]
                    x_rat.append(rat)
                    y_cdk6_c.append(s_c6)
                    y_drug_s.append(s_d)
                    y_disc6.append(s_c6 - s_d)
            r_rat_disc, p_rat_disc, n_rat = spearman_test(x_rat, y_disc6)
            r_rat_c6, p_rat_c6, _ = spearman_test(x_rat, y_cdk6_c)
            r_rat_dr, p_rat_dr, _ = spearman_test(x_rat, y_drug_s)

            # 2) CDKN2A (p16) protein vs Drug sensitivity AND vs Dual max(-CDK4, -CDK6) CRISPR in RB1-intact cells
            x_p16, y_p_dr, y_p_dual, y_p_disc = [], [], [], []
            for did, auc in dmap.items():
                if "RB1" in damaging.get(did, set()):
                    continue
                if did in pmat and "CDKN2A" in pmat[did] and did in crispr and "CDK4" in crispr[did] and "CDK6" in crispr[did]:
                    x_p16.append(pmat[did]["CDKN2A"])
                    s_d = 1.0 - auc
                    s_dual = max(-crispr[did]["CDK4"], -crispr[did]["CDK6"])
                    y_p_dr.append(s_d)
                    y_p_dual.append(s_dual)
                    y_p_disc.append(s_dual - s_d)
            r_p16_dr, p_p16_dr, n_p16 = spearman_test(x_p16, y_p_dr)
            r_p16_du, p_p16_du, _ = spearman_test(x_p16, y_p_dual)
            r_p16_di, p_p16_di, _ = spearman_test(x_p16, y_p_disc)

            drug_entry[cohort_lbl] = {
                "n_ratio_rb1_intact": n_rat,
                "r_log2_CDK6_CDK4_vs_discordance": round(r_rat_disc, 4),
                "p_log2_CDK6_CDK4_vs_discordance": p_rat_disc,
                "r_log2_CDK6_CDK4_vs_CDK6_crispr": round(r_rat_c6, 4),
                "p_log2_CDK6_CDK4_vs_CDK6_crispr": p_rat_c6,
                "r_log2_CDK6_CDK4_vs_drug": round(r_rat_dr, 4),
                "n_p16_rb1_intact": n_p16,
                "r_CDKN2A_prot_vs_drug": round(r_p16_dr, 4),
                "p_CDKN2A_prot_vs_drug": p_p16_dr,
                "r_CDKN2A_prot_vs_dual_CDK46_crispr": round(r_p16_du, 4),
                "p_CDKN2A_prot_vs_dual_CDK46_crispr": p_p16_du,
                "r_CDKN2A_prot_vs_dual_discordance": round(r_p16_di, 4),
                "p_CDKN2A_prot_vs_dual_discordance": p_p16_di,
            }
        cdk_summary[drug] = drug_entry
        modality_rows.append(
            {
                "system": "CDK4_6_Paralog_Stoichiometry",
                "agent": drug,
                "modality": "Dual_Catalytic_CDK4_6",
                "metric_1_name": "ProCan_r_log2CDK6_CDK4_vs_Discordance",
                "metric_1_val": drug_entry["procan_dia_ms"]["r_log2_CDK6_CDK4_vs_discordance"],
                "metric_2_name": "CCLE_TMT_r_log2CDK6_CDK4_vs_Discordance",
                "metric_2_val": drug_entry["ccle_tmt_ms"]["r_log2_CDK6_CDK4_vs_discordance"],
                "metric_3_name": "CCLE_TMT_r_p16_vs_DualCRISPR",
                "metric_3_val": drug_entry["ccle_tmt_ms"]["r_CDKN2A_prot_vs_dual_CDK46_crispr"],
                "p_value": drug_entry["procan_dia_ms"]["p_log2_CDK6_CDK4_vs_discordance"],
                "n": drug_entry["procan_dia_ms"]["n_ratio_rb1_intact"],
            }
        )

    # ==========================================================================
    # Write Structured TSV Outputs & Master JSON Summary
    # ==========================================================================
    print("Writing structured TSV tables and step2c_summary_metrics.json...")

    # 1. akt_288line_modality_discordance.tsv (includes all 302 raw-well lines with in_az_288_qc flag!)
    mapped_by_ncl = {m["ncl"]: m for m in mapped_akt}
    with open(os.path.join(OUT_DIR, "akt_288line_modality_discordance.tsv"), "w", newline="", encoding="utf-8") as f:
        cols = [
            "cell_line", "depmap_id", "in_az_288_qc", "lineage", "genotype_class", "doubling_time_h",
            "ipa_GI_le1_11uM", "iny03_GI_le1_11uM", "iny05_GI_le1_11uM", "delta_GI_le1_11uM", "delta_GI_le1_11uM_orth",
            "ipa_GI_370nM", "iny05_GI_370nM", "ipa_GI_1_11uM", "iny05_GI_1_11uM",
            "ipa_GI_3_33uM", "iny05_GI_3_33uM", "ipa_GI_10uM", "iny05_GI_10uM",
            "ipa_pGI50_az", "iny05_pGI50_az", "abcb1_tpm", "oos_pred_m2_signaling",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for ncl in all_302_ncls:
            did = alias_to_depmap.get(MANUAL_ALIASES.get(ncl, ncl)) or ""
            m = mapped_by_ncl.get(ncl)
            az_r = az_288.get(ncl)
            rc = raw_curves[ncl]
            w.writerow(
                {
                    "cell_line": az_r["cell_line"] if az_r else raw_cl_display[ncl],
                    "depmap_id": did,
                    "in_az_288_qc": 1 if az_r else 0,
                    "lineage": (m["lineage"] if m else az_panel_tissue.get(ncl, "")),
                    "genotype_class": (m.get("genotype_class", "") if m else ""),
                    "doubling_time_h": doubling_time.get(ncl, ""),
                    "ipa_GI_le1_11uM": round(rc["Ipatasertib"]["gi_le1uM"], 4),
                    "iny03_GI_le1_11uM": round(rc["INY-03-041"]["gi_le1uM"], 4),
                    "iny05_GI_le1_11uM": round(rc["INY-050-040"]["gi_le1uM"], 4),
                    "delta_GI_le1_11uM": round(rc["INY-050-040"]["gi_le1uM"] - rc["Ipatasertib"]["gi_le1uM"], 4),
                    "delta_GI_le1_11uM_orth": round(m["delta_gi_le1uM_orth"], 4) if m else "",
                    "ipa_GI_370nM": round(rc["Ipatasertib"]["gi_370nM"], 4),
                    "iny05_GI_370nM": round(rc["INY-050-040"]["gi_370nM"], 4),
                    "ipa_GI_1_11uM": round(rc["Ipatasertib"]["gi_1_11uM"], 4),
                    "iny05_GI_1_11uM": round(rc["INY-050-040"]["gi_1_11uM"], 4),
                    "ipa_GI_3_33uM": round(rc["Ipatasertib"]["gi_3_33uM"], 4),
                    "iny05_GI_3_33uM": round(rc["INY-050-040"]["gi_3_33uM"], 4),
                    "ipa_GI_10uM": round(rc["Ipatasertib"]["gi_10uM"], 4),
                    "iny05_GI_10uM": round(rc["INY-050-040"]["gi_10uM"], 4),
                    "ipa_pGI50_az": round(az_r["drugs"]["Ipatasertib"]["pGI50"], 4) if az_r else "",
                    "iny05_pGI50_az": round(az_r["drugs"]["INY-050-040"]["pGI50"], 4) if az_r else "",
                    "abcb1_tpm": round(m["abcb1_tpm"], 4) if m else "",
                    "oos_pred_m2_signaling": round(m["oos_pred_m2"], 4) if m else "",
                }
            )

    # 2. akt_cross_ms_replicated_biomarkers.tsv
    with open(os.path.join(OUT_DIR, "akt_cross_ms_replicated_biomarkers.tsv"), "w", newline="", encoding="utf-8") as f:
        cols = [
            "gene", "procan_n", "procan_r_le1uM", "procan_p_le1uM", "procan_r_le3uM",
            "ccle_tmt_n", "ccle_tmt_r_le1uM", "ccle_tmt_p_le1uM", "ccle_tmt_r_le3uM",
            "stouffer_z", "stouffer_meta_p", "stouffer_bh_fdr",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for row in replicated_dual_ms:
            w.writerow({k: row[k] for k in cols})

    # 3. pankinome_285drug_crispr_concordance.tsv
    with open(os.path.join(OUT_DIR, "pankinome_285drug_crispr_concordance.tsv"), "w", newline="", encoding="utf-8") as f:
        cols = [
            "drug", "primary_kinase", "annotated_kinases", "n_targets", "moa",
            "kinase_structural_class", "n_lines", "spearman_r_best_target", "p_best_target",
            "bh_fdr_best_target", "spearman_r_max_paralog", "p_max_paralog", "bh_fdr_max_paralog",
            "mean_viability_auc", "pct_auc_gt_1_hyperviability",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for row in kinome_atlas:
            w.writerow(row)

    # 4. modality_class_comparisons.tsv
    with open(os.path.join(OUT_DIR, "modality_class_comparisons.tsv"), "w", newline="", encoding="utf-8") as f:
        cols = [
            "system", "agent", "modality", "metric_1_name", "metric_1_val",
            "metric_2_name", "metric_2_val", "metric_3_name", "metric_3_val", "p_value", "n",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for row in modality_rows:
            w.writerow(row)

    # Select flagship cross-MS proteins for JSON highlight
    flagship_ms_genes = ["ENSA", "LSS", "PARP1", "ANXA1", "TGM2", "CAV1", "PRKCA", "ITGB1", "EGFR"]
    dual_ms_map = {x["gene"]: x for x in dual_ms_all}
    flagship_dual_ms = {g: dual_ms_map[g] for g in flagship_ms_genes if g in dual_ms_map}

    summary_json = {
        "metadata": {
            "step": "Step 2C — Pan-Cancer Multi-Omic & Kinome-Wide Modality Discordance Validation",
            "total_raw_az_wells": total_raw_wells,
            "n_complete_3drug_az_lines": len(all_302_ncls),
            "n_az_qc_288_lines": len(qc_288_ncls),
            "n_mapped_depmap_tpm_akt_lines": len(mapped_akt),
            "n_procan_mapped_depmap_lines": len(procan),
            "n_ccle_tmt_depmap_lines": len(ccle_ms),
            "n_ccle_rppa_depmap_lines": len(rppa),
            "n_chronos_crispr_lines": len(crispr),
        },
        "pillar1_akt_pancancer_modality_screen": {
            "dose_grid_uM": DOSE_GRID_UM,
            "raw_well_302_panel": dose_summary_302,
            "qc_288_panel_raw_wells": dose_summary_288,
            "az_288_parametric_summary": az_288_parametric,
            "confounder_and_covariate_audit": cov_audit,
            "abcb1_ols_deconfounding": {
                "n": len(mapped_akt),
                "intercept_le1_11uM": round(abcb1_a1, 4),
                "slope_abcb1_le1_11uM": round(abcb1_b1, 4),
                "slope_abcb1_le3_33uM": round(abcb1_b3, 4),
            },
            "chronos_akt_crispr_alignment": akt_crispr_alignment,
            "genotype_stratification": genotype_summary,
            "rppa_phosphoproteomic_biomarkers": {
                "n_tested_non_caution": len(rppa_raw_results),
                "n_fdr_lt_0_05_le1_11uM": sum(1 for x in rppa_raw_results if x["bh_fdr_le1_11uM"] < 0.05),
                "n_fdr_lt_0_10_le1_11uM": sum(1 for x in rppa_raw_results if x["bh_fdr_le1_11uM"] < 0.10),
                "top_20_antibodies": rppa_raw_results[:20],
            },
            "dual_ms_proteomics_replication": {
                "n_shared_proteins_tested": len(dual_ms_all),
                "n_replicated_both_p05_same_sign": len(replicated_dual_ms),
                "n_replicated_both_p05_and_meta_fdr05": len(replicated_dual_ms_fdr05),
                "flagship_mechanistic_proteins": flagship_dual_ms,
                "top_25_replicated": replicated_dual_ms[:25],
            },
            "leak_free_nested_cv_prediction": {
                "target_continuous": "Delta_GI_le1_11uM (INY-05-040 minus Ipatasertib, sub-micromolar selective window)",
                "target_binary": "Cytostatic-to-Cytotoxic Conversion at <=3.33 uM (Ipatasertib GI<=1.0 -> INY-05-040 GI>1.0)",
                "n_positive_cytotoxic_conversions": sum(y_cv_bin),
                "model0_clinical_lineage_dt_genotype": cv_m0,
                "model1_plus_abcb1_and_e3_ligase": cv_m1,
                "model2a_pre_step2c_canonical_pathway": cv_m2a,
                "model2b_inside_fold_multiomic_signaling": cv_m2b,
                "bootstrap_model1_vs_model0": comp_m1_vs_m0,
                "bootstrap_model2a_vs_model1": comp_m2a_vs_m1,
                "bootstrap_model2a_vs_model0": comp_m2a_vs_m0,
                "bootstrap_model2b_vs_model1": comp_m2b_vs_m1,
                "bootstrap_model2b_vs_model0": comp_m2b_vs_m0,
                "lineage_adjusted_sensitivity_check": {
                    "L0_lineage_genotype_dt": cv_l0,
                    "L1_plus_abcb1_e3": cv_l1,
                    "L2a_plus_pre_step2c_pathway": cv_l2a,
                    "L2b_plus_inside_fold_omics": cv_l2b,
                    "bootstrap_L2b_vs_L0": comp_l2b_vs_l0,
                    "bootstrap_L2b_vs_L1": comp_l2b_vs_l1,
                },
            },
        },
        "pillar2_pankinome_drug_crispr_atlas": kinome_summary,
        "pillar3_modality_class_contrasts": {
            "raf_monomer_vs_dimer_paradox": raf_summary,
            "mtor_allosteric_frb_vs_catalytic": mtor_summary,
            "cdk4_6_paralog_stoichiometry_vs_p16": cdk_summary,
        },
    }

    out_json_path = os.path.join(OUT_DIR, "step2c_summary_metrics.json")
    with open(out_json_path, "w", encoding="utf-8") as f:
        json.dump(summary_json, f, indent=2)

    print("\n=== STEP 2C PRODUCTION PIPELINE COMPLETE ===")
    p1 = summary_json["pillar1_akt_pancancer_modality_screen"]
    print(f"1. AZ AKT 302-line Raw Wells ({total_raw_wells} wells):")
    print(f"   @370 nM Cytotoxic (GI>1.0): Ipatasertib={p1['raw_well_302_panel']['per_drug']['Ipatasertib']['dose_profile'][5]['n_cytotoxic_GI_gt_1']}/302 vs INY-05-040={p1['raw_well_302_panel']['per_drug']['INY-050-040']['dose_profile'][5]['n_cytotoxic_GI_gt_1']}/302 (Fisher p={p1['raw_well_302_panel']['cytostatic_to_cytotoxic_conversion']['at_370nM_fisher_p']:.2e})")
    print(f"   @1.11 uM Cytotoxic (GI>1.0): Ipatasertib={p1['raw_well_302_panel']['per_drug']['Ipatasertib']['dose_profile'][6]['n_cytotoxic_GI_gt_1']}/302 vs INY-05-040={p1['raw_well_302_panel']['per_drug']['INY-050-040']['dose_profile'][6]['n_cytotoxic_GI_gt_1']}/302 (Fisher p={p1['raw_well_302_panel']['cytostatic_to_cytotoxic_conversion']['at_1_11uM_fisher_p']:.2e})")
    print(f"   @3.33 uM Cytotoxic Conversion: {p1['raw_well_302_panel']['cytostatic_to_cytotoxic_conversion']['at_3_33uM_count']} lines converted from cytostasis to net cell death (Fisher p={p1['raw_well_302_panel']['cytostatic_to_cytotoxic_conversion']['at_3_33uM_fisher_p']:.2e})")
    print(f"2. Chronos Pan-AKT Genetic Alignment (N={akt_crispr_alignment['n_cell_lines']}):")
    print(f"   Ipatasertib r={akt_crispr_alignment['ipatasertib_vs_max_AKT123_spearman_r']:+.3f} vs INY-05-040 r={akt_crispr_alignment['iny05040_vs_max_AKT123_spearman_r']:+.3f} | Residual Advantage r={akt_crispr_alignment['delta_GI_le1uM_orth_vs_max_AKT123_spearman_r']:+.3f} (p={akt_crispr_alignment['delta_GI_le1uM_orth_vs_max_AKT123_p']:.2e})")
    print(f"3. Dual-MS Replicated Biomarkers: {len(replicated_dual_ms)} proteins (p<0.05 same sign in BOTH ProCan & CCLE TMT; {len(replicated_dual_ms_fdr05)} at Stouffer FDR<0.05)")
    if "ENSA" in flagship_dual_ms:
        e = flagship_dual_ms["ENSA"]
        print(f"   ENSA (PP2A-B55 inhibitor): ProCan r={e['procan_r_le1uM']:+.3f} (p={e['procan_p_le1uM']:.2e}), CCLE TMT r={e['ccle_tmt_r_le1uM']:+.3f} (p={e['ccle_tmt_p_le1uM']:.2e}), Meta FDR={e['stouffer_bh_fdr']:.2e}")
    if "LSS" in flagship_dual_ms:
        l = flagship_dual_ms["LSS"]
        print(f"   LSS (Sterol synthase):     ProCan r={l['procan_r_le1uM']:+.3f} (p={l['procan_p_le1uM']:.2e}), CCLE TMT r={l['ccle_tmt_r_le1uM']:+.3f} (p={l['ccle_tmt_p_le1uM']:.2e}), Meta FDR={l['stouffer_bh_fdr']:.2e}")
    print(f"4. Leak-Free 5-Fold Nested CV (N={cv_m2b['n_samples']}):")
    print(f"   Model 0  (Lineage+DT+Genotype):        OOS r={cv_m0['oos_pearson_r']:+.3f}, ROC-AUC={cv_m0['oos_cytotoxic_roc_auc']:.3f}")
    print(f"   Model 1  (+ABCB1 & E3 Ligase):         OOS r={cv_m1['oos_pearson_r']:+.3f}, ROC-AUC={cv_m1['oos_cytotoxic_roc_auc']:.3f}")
    print(f"   Model 2A (+Pre-Step2C Pathway Panel):  OOS r={cv_m2a['oos_pearson_r']:+.3f} (CI {cv_m2a['oos_pearson_r_ci95']}), ROC-AUC={cv_m2a['oos_cytotoxic_roc_auc']:.3f} | vs M1 dr={comp_m2a_vs_m1['delta_pearson_r']:+.3f} (p={comp_m2a_vs_m1['delta_pearson_r_boot_p']})")
    print(f"   Model 2B (+Inside-Fold Multi-Omics):   OOS r={cv_m2b['oos_pearson_r']:+.3f} (CI {cv_m2b['oos_pearson_r_ci95']}), ROC-AUC={cv_m2b['oos_cytotoxic_roc_auc']:.3f} | vs M1 dr={comp_m2b_vs_m1['delta_pearson_r']:+.3f} (p={comp_m2b_vs_m1['delta_pearson_r_boot_p']})")
    print(f"5. Pan-Kinome 285-Drug Atlas: median r={kinome_summary['median_spearman_r_best_target']:+.3f} | Single-Axis RTK/Lipid median r={kinome_summary['structural_class_comparison']['single_axis_median_r']:+.3f} vs Multi-Domain Scaffold median r={kinome_summary['structural_class_comparison']['multidomain_scaffold_median_r']:+.3f} (Welch p={kinome_summary['structural_class_comparison']['welch_p']:.2e})")


if __name__ == "__main__":
    main()
