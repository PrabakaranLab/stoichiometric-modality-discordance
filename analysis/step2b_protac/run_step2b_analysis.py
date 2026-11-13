#!/usr/bin/env python3
"""
Step 2B Empirical Validation Pipeline (v2 — Peer-Reviewer Hardened):
Stoichiometric Sequestration Governs Inhibitor-Degrader Discordance and
Non-Catalytic Scaffolding Across Human Kinase Networks (Theorems 1(3), 2, 2b, 4).

Datasets analyzed (100% public, channel-annotated, zero wet-lab experiments):
1. AKT Degrader (INY-05-040) vs Parental ATP-Competitive Inhibitor (GDC-0068 / Ipatasertib):
   Erickson, Dugourd, Madsen, Saez-Rodriguez, Fischer, Gray & Toker, Science Signaling (2024),
   DOI: 10.1126/scisignal.adf2670 (Zenodo 10510991, OSF 3ay2w/mx4u3, PRIDE PXD036614; paired with Step 2A PXD021836).
2. BTK-WT vs Gatekeeper (BTK-T474I) vs Kinase-Dead Scaffolding Mutant (BTK-L528W) +/- Acute 1h Pirtobrutinib:
   Montoya, Bourcier, Noviski, Lu, Thompson, Abdel-Wahab et al., Science (2024),
   DOI: 10.1126/science.adi5798 (PRIDE PXD039012, TMTpro 16-plex anti-pY phosphoproteomics).
3. CDK6 Degraders (BSJ-03-123, YKL-06-102) vs Parental Palbociclib, Pomalidomide & Unlinked Pom+Palb at 3h & 24h:
   Ng, Ramberger, Mertins, Kronke et al., Nature Communications (2022),
   DOI: 10.1038/s41467-022-28515-1 (PRIDE PXD021265, matched Global Proteome + IMAC Phosphoproteome).

Methodological Safeguards (v2 Reviewer Audit):
- System 1 (AKT): Distinguishes experimental differential t-statistics (RNA-seq limma, Dorothea VIPER TF,
  LC-MS metabolomics) from CPLEX ILP solver-shuffle ensemble stability (eliminating pseudo-replicated Welch
  t-tests across solver restarts), and runs 5-fold cross-validation on the strictly GDC-0068-derived graph
  (zero transductive edge-selection leakage from Degrader subnetworks).
- System 2 (BTK): Collapses redundant peptidoforms (missed cleavages, Met oxidation, Asn/Gln deamidation)
  to unique non-redundant phosphorylation sites, performs formal 2x2 Smyth Empirical-Bayes Drug x Genotype
  (WT vs T474I) interaction tests, and runs all 6 disjoint split-replicate out-of-sample checks to eliminate
  regression-to-the-mean ("winner's curse").
- System 3 (CDK6): Calibrates 24h protein-matched phosphorylation residuals via empirical OLS regression
  (R = Z_phospho - beta_arm * Z_protein, beta = 0.31-0.39) plus strict abundance-invariant raw phosphosite
  filtering (|Z_protein| < 2.0) to prevent 1:1 Z-score over-subtraction artifacts on cell-cycle-depleted proteins.
"""

import csv
import glob
import json
import math
import os
import random
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import deque

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA_DIR = os.path.join(BASE_DIR, "data", "step2b_protac")
OUT_DIR = os.path.join(BASE_DIR, "analysis", "step2b_protac", "results")
os.makedirs(OUT_DIR, exist_ok=True)


# ==============================================================================
# Pure-Python Exact & Empirical-Bayes Statistical Utilities (Zero External Deps)
# ==============================================================================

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


def pearson_r(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = mean(xs), mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den > 0 else 0.0


def ols_slope(xs, ys):
    """OLS slope beta in y = alpha + beta * x."""
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = mean(xs), mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den > 0 else 0.0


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
    if df <= 0:
        return 1.0
    x = df / (df + t_val * t_val)
    return max(0.0, min(1.0, betainc_reg(0.5 * df, 0.5, x)))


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


def trigamma(x):
    res = 0.0
    while x < 6.0:
        res += 1.0 / (x * x)
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    res += inv + 0.5 * inv2 + inv2 * inv * (1.0 / 6.0 - inv2 * (1.0 / 30.0 - inv2 / 42.0))
    return res


def digamma(x):
    res = 0.0
    while x < 6.0:
        res -= 1.0 / x
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    res += math.log(x) - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 / 252.0))
    return res


def fit_smyth_prior(s2_list, df_resid):
    """Smyth (2004) empirical-Bayes hyperparameter estimation (d0, s0^2) for moderated t-tests."""
    valid = [s2 for s2 in s2_list if s2 > 1e-20]
    if len(valid) < 10:
        return 4.0, median(s2_list) if s2_list else 0.05
    zs = [math.log(s2) - digamma(0.5 * df_resid) + math.log(0.5 * df_resid) for s2 in valid]
    mean_z = mean(zs)
    var_z = variance(zs, 1)
    target_trig = max(1e-6, var_z - trigamma(0.5 * df_resid))
    lo, hi = 0.05, 500.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if trigamma(0.5 * mid) > target_trig:
            lo = mid
        else:
            hi = mid
    d0 = 0.5 * (lo + hi)
    s0_sq = math.exp(mean_z + digamma(0.5 * d0) - math.log(0.5 * d0))
    return d0, s0_sq


def bootstrap_ci_mean(vals, n_boot=2000, rng=None):
    if not vals:
        return (0.0, 0.0)
    if rng is None:
        rng = random.Random(20261113)
    n = len(vals)
    boots = []
    for _ in range(n_boot):
        s = sum(vals[rng.randrange(n)] for _ in range(n)) / n
        boots.append(s)
    boots.sort()
    return (boots[int(0.025 * n_boot)], boots[int(0.975 * n_boot)])


# ==============================================================================
# XLSX Streaming Reader
# ==============================================================================

def col_letters_to_idx(cell_ref):
    letters = ""
    for ch in cell_ref:
        if ch.isalpha():
            letters += ch
        else:
            break
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def load_xlsx_sheet(path, sheet_name):
    ns = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_map = {r.attrib.get("Id"): r.attrib.get("Target") for r in rels}
        sst = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("main:si", ns):
                sst.append("".join(si.itertext()))
        target = None
        for s in wb.findall(".//main:sheet", ns):
            if s.attrib.get("name") == sheet_name:
                rid = s.attrib.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
                target = rid_map[rid]
                if not target.startswith("xl/"):
                    target = "xl/" + target.lstrip("/")
                break
        if not target:
            raise ValueError(f"Sheet {sheet_name} not found in {path}")
        rows_out = []
        with z.open(target) as f:
            header_len = 0
            for _, elem in ET.iterparse(f, events=("end",)):
                if elem.tag.endswith("}row"):
                    row_dict = {}
                    max_c = -1
                    for c in elem:
                        if not c.tag.endswith("}c"):
                            continue
                        ref = c.attrib.get("r", "")
                        cidx = col_letters_to_idx(ref) if ref else (max_c + 1)
                        if cidx > max_c:
                            max_c = cidx
                        t = c.attrib.get("t", "")
                        val = ""
                        for child in c:
                            if child.tag.endswith("}v") and child.text is not None:
                                val = sst[int(child.text)] if t == "s" else child.text
                            elif child.tag.endswith("}is"):
                                val = "".join(child.itertext())
                        row_dict[cidx] = val
                    width = max(header_len, max_c + 1)
                    if not rows_out:
                        header_len = width
                    rows_out.append([row_dict.get(i, "") for i in range(width)])
                    elem.clear()
        return rows_out


# ==============================================================================
# SYSTEM 1: AKT PROTAC (INY-05-040) vs Parental GDC-0068 (Science Signaling 2024)
# ==============================================================================

ENTREZ_TO_SYMBOL = {
    "X6720": "SREBF1",
    "X6721": "SREBF2",
    "X196": "AHR",
    "X1050": "CEBPA",
    "X6773": "STAT2",
    "X6307": "MSMO1",
    "X3638": "INSIG1",
    "X3949": "LDLR",
    "X6713": "SQLE",
    "X8660": "IRS2",
    "X2065": "ERBB3",
    "X54800": "KLHL24",
    "X1316": "KLF6",
    "X3491": "CCN1",
}


def analyze_akt_system(rng):
    print("Analyzing System 1: AKT Degrader (INY-05-040) vs Parental GDC-0068 (Erickson et al., Sci. Signal. 2024)...")
    akt_dir = os.path.join(DATA_DIR, "zenodo10510991_akt")

    # 1A. MOLT4 4h 250nM INY-05-040 TMT11-MS3 Global Proteomics (Table S3)
    molt4_path = os.path.join(akt_dir, "osf_mx4u3_Table S3_INY05040_Proteomics_Molt4_4hr_250nM_hitlist.csv")
    with open(molt4_path) as f:
        molt4_rows = list(csv.DictReader(f))
    molt4_sorted = sorted(molt4_rows, key=lambda r: float(r["logFC"]))
    rank_map = {r["ID"]: idx + 1 for idx, r in enumerate(molt4_sorted)}

    key_molt4 = {}
    for g in ["AKT1", "AKT2", "AKT3", "IKZF1", "IKZF3", "ZFP91", "GSPT1", "PDPK1", "MTOR", "MAPK8", "MAPK9", "MAPK14"]:
        matches = [r for r in molt4_rows if r["ID"] == g]
        if matches:
            r0 = matches[0]
            key_molt4[g] = {
                "uniprot": r0[""],
                "log2FC": round(float(r0["logFC"]), 4),
                "fold_remaining_pct": round(100.0 * (2.0 ** float(r0["logFC"])), 2),
                "p_val": float(r0["P.Value"]),
                "q_val": float(r0["adj.P.Val"]),
                "degradation_rank": rank_map[g],
            }

    # 1B. KinomeScan biochemical selectivity (Table S2, 1 uM INY-05-040 across 468 kinases)
    ambit_path = os.path.join(akt_dir, "osf_mx4u3_Table S2_INY-05-040_Ambit Raw.csv")
    with open(ambit_path) as f:
        ambit_rows = list(csv.DictReader(f))
    potent_binders = [
        {"target": r["DiscoveRx Gene Symbol"], "gene": r["Entrez Gene Symbol"], "pct_ctrl": float(r["Percent Control"])}
        for r in ambit_rows
        if float(r["Percent Control"]) <= 10.0
    ]
    potent_binders.sort(key=lambda x: x["pct_ctrl"])

    # 1C. Experimental Multi-Omic Differential t-Statistics (RNA-seq limma 10h, Dorothea VIPER TF 10h, Metabolomics 24h)
    def read_single_row_csv(p):
        with open(p) as f:
            rows_c = list(csv.reader(f))
            return {k: float(v) for k, v in zip(rows_c[0], rows_c[1]) if v not in ("", "NA")}

    tf_deg = read_single_row_csv(os.path.join(akt_dir, "cosmos_setup/input_files_COSMOS_HPC/2021-06-07_COSMOS_TF_t_Degrader_10h.csv"))
    tf_inh = read_single_row_csv(os.path.join(akt_dir, "cosmos_setup/input_files_COSMOS_HPC/2021-06-07_COSMOS_TF_t_GDC0068_10h.csv"))
    rna_deg = read_single_row_csv(os.path.join(akt_dir, "cosmos_setup/input_files_COSMOS_HPC/2021-06-09_COSMOS_RNA_t_Degrader_10h.csv"))
    rna_inh = read_single_row_csv(os.path.join(akt_dir, "cosmos_setup/input_files_COSMOS_HPC/2021-06-09_COSMOS_RNA_t_GDC0068_10h.csv"))
    met_deg = read_single_row_csv(os.path.join(akt_dir, "cosmos_setup/input_files_COSMOS_HPC/2021-06-02_COSMOS_metabo_t_Degrader_24h.csv"))
    met_inh = read_single_row_csv(os.path.join(akt_dir, "cosmos_setup/input_files_COSMOS_HPC/2021-06-02_COSMOS_metabo_t_GDC0068_24h.csv"))

    shared_tf_keys = sorted(set(tf_deg) & set(tf_inh))
    shared_rna_keys = sorted(set(rna_deg) & set(rna_inh))
    shared_met_keys = sorted(set(met_deg) & set(met_inh))

    exp_multiomics = {
        "dorothea_tf_10h_shared": len(shared_tf_keys),
        "dorothea_tf_10h_pearson_r": round(pearson_r([tf_deg[k] for k in shared_tf_keys], [tf_inh[k] for k in shared_tf_keys]), 4),
        "rna_limma_10h_shared": len(shared_rna_keys),
        "rna_limma_10h_pearson_r": round(pearson_r([rna_deg[k] for k in shared_rna_keys], [rna_inh[k] for k in shared_rna_keys]), 4),
        "metabo_24h_shared": len(shared_met_keys),
        "metabo_24h_pearson_r": round(pearson_r([met_deg[k] for k in shared_met_keys], [met_inh[k] for k in shared_met_keys]), 4),
        "metabo_24h_degrader_exclusive_entries": len(set(met_deg) - set(met_inh)),
        "metabo_24h_gdc0068_exclusive_entries": len(set(met_inh) - set(met_deg)),
        "flagship_experimental_contrasts": [
            {
                "id": k,
                "symbol": sym,
                "layer": layer,
                "t_degrader_10h": round((tf_deg if layer == "VIPER_TF" else rna_deg)[k], 3),
                "t_gdc0068_10h": round((tf_inh if layer == "VIPER_TF" else rna_inh)[k], 3),
                "delta_t": round((tf_deg if layer == "VIPER_TF" else rna_deg)[k] - (tf_inh if layer == "VIPER_TF" else rna_inh)[k], 3),
            }
            for k, sym, layer in [
                ("X6720", "SREBF1", "VIPER_TF"),
                ("X6721", "SREBF2", "VIPER_TF"),
                ("X196", "AHR", "VIPER_TF"),
                ("X6307", "MSMO1", "RNA_limma"),
                ("X3638", "INSIG1", "RNA_limma"),
                ("X3949", "LDLR", "RNA_limma"),
                ("X6713", "SQLE", "RNA_limma"),
                ("X8660", "IRS2", "RNA_limma"),
                ("X2065", "ERBB3", "RNA_limma"),
            ]
        ],
    }

    # 1D. COSMOS Signed Causal Network Ensembles (11 Degrader CPLEX runs vs 8 GDC-0068 CPLEX runs, mipGAP <= 5%)
    # NOTE (v2 Reviewer Fix): Because runs reflect shuffled-input CPLEX ILP near-optimal ensembles on the same
    # experimental differential vectors, node consistency is quantified strictly by ensemble run stability (k/N)
    # rather than pseudo-replicated Welch t-tests!
    deg_att = sorted(glob.glob(os.path.join(akt_dir, "cosmos_analysis/data_input/*degrader/*full_att.csv")))
    inh_att = sorted(glob.glob(os.path.join(akt_dir, "cosmos_analysis/data_input/*GDC0068/*full_att.csv")))
    deg_sif = sorted(glob.glob(os.path.join(akt_dir, "cosmos_analysis/data_input/*degrader/*full_sif.csv")))
    inh_sif = sorted(glob.glob(os.path.join(akt_dir, "cosmos_analysis/data_input/*GDC0068/*full_sif.csv")))

    def load_runs(att_files, sif_files):
        node_vals = {}
        node_meta = {}
        for af in att_files:
            seen = set()
            with open(af) as f:
                for r in csv.DictReader(f):
                    nd = r["Nodes"]
                    if nd in seen:
                        continue
                    seen.add(nd)
                    node_vals.setdefault(nd, []).append(float(r["AvgAct"]))
                    node_meta[nd] = (int(r["measured"]), r["type"])
        edge_counts = {}
        for sf in sif_files:
            with open(sf) as f:
                for r in csv.DictReader(f):
                    u, v = r["Node1"], r["Node2"]
                    s = 1 if float(r["Sign"]) > 0 else -1
                    w = float(r["Weight"])
                    if w > 0:
                        edge_counts[(u, v, s)] = edge_counts.get((u, v, s), 0) + 1
        return node_vals, node_meta, edge_counts

    d_vals, d_meta, d_edges = load_runs(deg_att, deg_sif)
    i_vals, i_meta, i_edges = load_runs(inh_att, inh_sif)

    # Full union PKN graph (for descriptive hop mapping across all nodes)
    edge_sign_tally = {}
    edge_weight_tally = {}
    for (u, v, s), cnt in list(d_edges.items()) + list(i_edges.items()):
        edge_sign_tally.setdefault((u, v), {})[s] = edge_sign_tally.get((u, v), {}).get(s, 0) + cnt
        edge_weight_tally[(u, v)] = edge_weight_tally.get((u, v), 0) + cnt

    pkn_adj = {}
    unambig_edges = 0
    for (u, v), smap in edge_sign_tally.items():
        if len(smap) == 1:
            s = next(iter(smap.keys()))
            w = edge_weight_tally[(u, v)]
            pkn_adj.setdefault(u, []).append((v, s, w))
            unambig_edges += 1

    # Strictly GDC-0068-ONLY graph (ZERO Degrader active-subnetwork edge selection for leak-free CV!)
    inh_only_sign = {}
    for (u, v, s), cnt in i_edges.items():
        inh_only_sign.setdefault((u, v), {})[s] = cnt
    inh_only_adj = {}
    inh_only_undir = {}
    inh_only_unambig_edges = 0
    for (u, v), smap in inh_only_sign.items():
        if len(smap) == 1:
            s, w = next(iter(smap.items()))
            inh_only_adj.setdefault(u, []).append((v, s, w))
            inh_only_undir.setdefault(u, []).append((v, s, w))
            inh_only_undir.setdefault(v, []).append((u, s, w))
            inh_only_unambig_edges += 1

    def bfs_akt_polarity(adj_graph):
        dist_map = {"AKT1": 0, "AKT2": 0}
        pol_map = {"AKT1": [-1], "AKT2": [-1]}
        q = deque(["AKT1", "AKT2"])
        while q:
            u = q.popleft()
            du = dist_map[u]
            usign = 1 if sum(pol_map[u]) >= 0 else -1
            for v, es, _ in adj_graph.get(u, []):
                ps = usign * es
                if v not in dist_map:
                    dist_map[v] = du + 1
                    pol_map[v] = [ps]
                    q.append(v)
                elif dist_map[v] == du + 1:
                    pol_map[v].append(ps)
        return dist_map, pol_map

    dist_akt, pol_akt = bfs_akt_polarity(pkn_adj)
    dist_inh_only, pol_inh_only = bfs_akt_polarity(inh_only_adj)

    shared_nodes = sorted(set(d_vals.keys()) & set(i_vals.keys()))
    node_records = []
    for nd in shared_nodes:
        dv = d_vals[nd]
        iv = i_vals[nd]
        dm, im = mean(dv), mean(iv)
        meas, ntype = d_meta.get(nd) or i_meta.get(nd)
        hop = dist_akt.get(nd, -1)
        votes = pol_akt.get(nd, [])
        pred_pol = (1 if sum(votes) > 0 else (-1 if sum(votes) < 0 else 0)) if votes else 0

        # Ensemble sign stability (fraction of CPLEX runs matching modality mean sign)
        deg_stab = sum(1 for x in dv if x * dm > 0) / len(dv) if abs(dm) > 1e-6 else 0.0
        inh_stab = sum(1 for x in iv if x * im > 0) / len(iv) if abs(im) > 1e-6 else 0.0
        opp = bool(dm * im < 0 and abs(dm - im) >= 0.5)
        stable_opp = bool(opp and deg_stab >= 0.80 and inh_stab >= 0.80 and len(dv) >= 5 and len(iv) >= 5)

        node_records.append({
            "node": nd,
            "measured": meas,
            "node_type": ntype,
            "deg_mean": round(dm, 4),
            "inh_mean": round(im, 4),
            "delta_mod": round(dm - im, 4),
            "deg_n": len(dv),
            "inh_n": len(iv),
            "deg_sign_stability": round(deg_stab, 3),
            "inh_sign_stability": round(inh_stab, 3),
            "hop_from_akt": hop,
            "akt_tree_pred_sign": pred_pol,
            "opposite_sign": opp,
            "stable_ensemble_opposite": stable_opp,
        })

    # Export full TSV (with ensemble stability rather than solver-shuffle p-values)
    tsv_akt = os.path.join(OUT_DIR, "akt_cosmos_modality_discordance.tsv")
    with open(tsv_akt, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["node", "node_type", "measured", "hop_from_akt", "akt_tree_pred_sign",
                    "deg_mean", "inh_mean", "delta_mod", "opposite_sign", "stable_ensemble_opposite",
                    "deg_n", "inh_n", "deg_sign_stability", "inh_sign_stability"])
        for rec in sorted(node_records, key=lambda x: abs(x["delta_mod"]), reverse=True):
            w.writerow([rec["node"], rec["node_type"], rec["measured"], rec["hop_from_akt"], rec["akt_tree_pred_sign"],
                        rec["deg_mean"], rec["inh_mean"], rec["delta_mod"], int(rec["opposite_sign"]),
                        int(rec["stable_ensemble_opposite"]), rec["deg_n"], rec["inh_n"],
                        rec["deg_sign_stability"], rec["inh_sign_stability"]])

    # Theorem 4.2 & 4.3 Hop-by-Hop Forward Polarity Decay Analysis
    hop_table = []
    for label, hop_test in [("d=1 (Direct)", lambda h: h == 1),
                            ("d=2 (2-Hop)", lambda h: h == 2),
                            ("d=3 (3-Hop)", lambda h: h == 3),
                            ("d=4 (4-Hop)", lambda h: h == 4),
                            ("d>=5 (Deep/Cyclic)", lambda h: h >= 5)]:
        gdc_ok, gdc_n = 0, 0
        deg_ok, deg_n = 0, 0
        opp_cnt, act_shared_n = 0, 0
        for nd, h in dist_akt.items():
            if not hop_test(h):
                continue
            votes = pol_akt[nd]
            pred = 1 if sum(votes) > 0 else (-1 if sum(votes) < 0 else 0)
            if pred == 0:
                continue
            if nd in i_vals and abs(mean(i_vals[nd])) > 0.2:
                gdc_n += 1
                if mean(i_vals[nd]) * pred > 0:
                    gdc_ok += 1
            if nd in d_vals and abs(mean(d_vals[nd])) > 0.2:
                deg_n += 1
                if mean(d_vals[nd]) * pred > 0:
                    deg_ok += 1
        for rec in node_records:
            if rec["hop_from_akt"] >= 0 and hop_test(rec["hop_from_akt"]):
                if abs(rec["deg_mean"]) > 0.2 and abs(rec["inh_mean"]) > 0.2:
                    act_shared_n += 1
                    if rec["deg_mean"] * rec["inh_mean"] < 0:
                        opp_cnt += 1
        hop_table.append({
            "stratum": label,
            "inh_sign_acc": round(gdc_ok / gdc_n, 4) if gdc_n else 0.0,
            "inh_matches": f"{gdc_ok}/{gdc_n}",
            "inh_binom_p": exact_binomial_two_sided_p(gdc_ok, gdc_n, 0.5),
            "deg_sign_acc": round(deg_ok / deg_n, 4) if deg_n else 0.0,
            "deg_matches": f"{deg_ok}/{deg_n}",
            "deg_binom_p": exact_binomial_two_sided_p(deg_ok, deg_n, 0.5),
            "modality_opp_rate": round(opp_cnt / act_shared_n, 4) if act_shared_n else 0.0,
            "modality_opp_counts": f"{opp_cnt}/{act_shared_n}",
        })

    unreach_shared = [rec for rec in node_records if rec["hop_from_akt"] == -1 and abs(rec["deg_mean"]) > 0.2 and abs(rec["inh_mean"]) > 0.2]
    unreach_opp = sum(1 for rec in unreach_shared if rec["deg_mean"] * rec["inh_mean"] < 0)

    # 100% LEAK-FREE Out-of-Sample 5-Fold Stratified Cross-Validation (50 repeats):
    # Graph topology & hop polarity built STRICTLY from GDC-0068 inhibitor edges ONLY (inh_only_undir / inh_only_adj),
    # with ZERO access to Degrader active-subnetwork edge selection!
    eval_nodes = []
    for rec in node_records:
        if abs(rec["deg_mean"]) > 0.25 and abs(rec["inh_mean"]) > 0.25:
            nd = rec["node"]
            votes_i = pol_inh_only.get(nd, [])
            pred_pol_i = (1 if sum(votes_i) > 0 else (-1 if sum(votes_i) < 0 else 0)) if votes_i else 0
            eval_nodes.append({
                "node": nd,
                "deg_mean": rec["deg_mean"],
                "inh_mean": rec["inh_mean"],
                "node_type": rec["node_type"],
                "hop_inh": dist_inh_only.get(nd, -1),
                "pred_pol_inh": pred_pol_i,
            })

    cv_m0_acc, cv_m1_acc, cv_m2_acc = [], [], []
    cv_m0_mcc, cv_m1_mcc, cv_m2_mcc = [], [], []
    cv_disc_f1_m0, cv_disc_f1_m1, cv_disc_f1_m2 = [], [], []

    def binary_mcc_acc(y_true, y_pred):
        tp = sum(1 for yt, yp in zip(y_true, y_pred) if yt == 1 and yp == 1)
        tn = sum(1 for yt, yp in zip(y_true, y_pred) if yt == -1 and yp == -1)
        fp = sum(1 for yt, yp in zip(y_true, y_pred) if yt == -1 and yp == 1)
        fn = sum(1 for yt, yp in zip(y_true, y_pred) if yt == 1 and yp == -1)
        acc = (tp + tn) / max(1, len(y_true))
        den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        mcc = (tp * tn - fp * fn) / den if den > 0 else 0.0
        return acc, mcc

    def binary_f1_pos(y_true_01, y_pred_01):
        tp = sum(1 for yt, yp in zip(y_true_01, y_pred_01) if yt == 1 and yp == 1)
        fp = sum(1 for yt, yp in zip(y_true_01, y_pred_01) if yt == 0 and yp == 1)
        fn = sum(1 for yt, yp in zip(y_true_01, y_pred_01) if yt == 1 and yp == 0)
        return (2.0 * tp) / (2.0 * tp + fp + fn) if (2 * tp + fp + fn) > 0 else 0.0

    for _ in range(50):
        pos_recs = [r for r in eval_nodes if r["deg_mean"] > 0]
        neg_recs = [r for r in eval_nodes if r["deg_mean"] < 0]
        rng.shuffle(pos_recs)
        rng.shuffle(neg_recs)
        folds = [[] for _ in range(5)]
        for idx_i, r in enumerate(pos_recs + neg_recs):
            folds[idx_i % 5].append(r)

        y_true_all = []
        m0_pred_all, m1_pred_all, m2_pred_all = [], [], []
        disc_true_all, disc_m0_all, disc_m1_all, disc_m2_all = [], [], [], []

        for f_idx in range(5):
            test_set = folds[f_idx]
            train_set = [r for k in range(5) if k != f_idx for r in folds[k]]
            train_deg_map = {r["node"]: r["deg_mean"] for r in train_set}

            bin_deg_sum = {}
            bin_disc_rate = {}
            for r in train_set:
                hb = r["hop_inh"] if 0 <= r["hop_inh"] <= 3 else 4
                key = (hb, r["node_type"])
                bin_deg_sum.setdefault(key, []).append(1 if r["deg_mean"] > 0 else -1)
                bin_disc_rate.setdefault(key, []).append(1 if r["deg_mean"] * r["inh_mean"] < 0 else 0)
            global_maj = 1 if sum(1 if r["deg_mean"] > 0 else -1 for r in train_set) >= 0 else -1

            for r in test_set:
                nd = r["node"]
                yt = 1 if r["deg_mean"] > 0 else -1
                y_true_all.append(yt)
                disc_true_all.append(1 if r["deg_mean"] * r["inh_mean"] < 0 else 0)
                inh_s = 1 if r["inh_mean"] > 0 else -1

                # Model 0: single-target forward AKT1/2 tree polarity on GDC-0068 graph
                p0 = r["pred_pol_inh"] if r["pred_pol_inh"] != 0 else global_maj
                m0_pred_all.append(p0)
                disc_m0_all.append(1 if p0 * inh_s < 0 else 0)

                # Model 1: unsigned topology stratum predictor (GDC-0068 hop bin x node_type)
                hb = r["hop_inh"] if 0 <= r["hop_inh"] <= 3 else 4
                key = (hb, r["node_type"])
                p1 = 1 if sum(bin_deg_sum.get(key, [global_maj])) >= 0 else -1
                m1_pred_all.append(p1)
                disc_m1_all.append(1 if mean(bin_disc_rate.get(key, [0])) >= 0.5 else 0)

                # Model 2: Leak-free Theorem 2+4 signed message-passing strictly over GDC-0068 edges!
                msg_deg = 0.0
                for nb, es, wt in inh_only_undir.get(nd, []):
                    if nb in train_deg_map:
                        msg_deg += es * wt * train_deg_map[nb]
                    else:
                        for nb2, es2, wt2 in inh_only_undir.get(nb, []):
                            if nb2 != nd and nb2 in train_deg_map:
                                msg_deg += (es * es2) * 0.25 * min(wt, wt2) * train_deg_map[nb2]
                p2 = 1 if msg_deg > 0 else (-1 if msg_deg < 0 else p0)
                m2_pred_all.append(p2)
                disc_m2_all.append(1 if p2 * inh_s < 0 else 0)

        a0, mcc0 = binary_mcc_acc(y_true_all, m0_pred_all)
        a1, mcc1 = binary_mcc_acc(y_true_all, m1_pred_all)
        a2, mcc2 = binary_mcc_acc(y_true_all, m2_pred_all)
        cv_m0_acc.append(a0)
        cv_m1_acc.append(a1)
        cv_m2_acc.append(a2)
        cv_m0_mcc.append(mcc0)
        cv_m1_mcc.append(mcc1)
        cv_m2_mcc.append(mcc2)
        cv_disc_f1_m0.append(binary_f1_pos(disc_true_all, disc_m0_all))
        cv_disc_f1_m1.append(binary_f1_pos(disc_true_all, disc_m1_all))
        cv_disc_f1_m2.append(binary_f1_pos(disc_true_all, disc_m2_all))

    def ci95_50(arr):
        s = sorted(arr)
        return [round(s[1], 4), round(s[48], 4)]

    opp_shared = sorted([r for r in node_records if r["opposite_sign"]], key=lambda x: abs(x["delta_mod"]), reverse=True)
    stable_opp_shared = [r for r in opp_shared if r["stable_ensemble_opposite"]]
    deg_excl = [nd for nd, vs in d_vals.items() if nd not in i_vals and len(vs) >= 8]
    inh_excl = [nd for nd, vs in i_vals.items() if nd not in d_vals and len(vs) >= 6]

    return {
        "molt4_total_proteins": len(molt4_rows),
        "molt4_key_targets": key_molt4,
        "kinomescan_total_tested": len(ambit_rows),
        "kinomescan_potent_lte10pct_ctrl": potent_binders,
        "experimental_multiomics_10h_24h": exp_multiomics,
        "cosmos_runs_degrader": len(deg_att),
        "cosmos_runs_gdc0068": len(inh_att),
        "cosmos_unique_nodes": len(set(d_vals) | set(i_vals)),
        "cosmos_shared_nodes": len(shared_nodes),
        "cosmos_unambig_signed_edges": unambig_edges,
        "cosmos_gdc0068_only_unambig_edges": inh_only_unambig_edges,
        "cosmos_opposite_sign_nodes": len(opp_shared),
        "cosmos_stable_80pct_ensemble_opposite_nodes": len(stable_opp_shared),
        "cosmos_degrader_exclusive_nodes": len(deg_excl),
        "cosmos_gdc0068_exclusive_nodes": len(inh_excl),
        "upstream_collateral_opposite_rate": f"{unreach_opp}/{len(unreach_shared)} ({round(100*unreach_opp/max(1,len(unreach_shared)),1)}%)",
        "theorem4_hop_polarity_decay": hop_table,
        "leak_free_cv_5fold_50rep_gdc0068_graph": {
            "graph_construction": "Strictly GDC-0068 inhibitor edges only (zero Degrader edge-selection leakage)",
            "n_evaluated_active_nodes": len(eval_nodes),
            "model0_single_target_tree_acc": round(mean(cv_m0_acc), 4),
            "model0_single_target_tree_acc_ci95": ci95_50(cv_m0_acc),
            "model0_single_target_tree_mcc": round(mean(cv_m0_mcc), 4),
            "model0_single_target_tree_mcc_ci95": ci95_50(cv_m0_mcc),
            "model0_discordance_f1": round(mean(cv_disc_f1_m0), 4),
            "model0_discordance_f1_ci95": ci95_50(cv_disc_f1_m0),
            "model1_unsigned_topology_acc": round(mean(cv_m1_acc), 4),
            "model1_unsigned_topology_acc_ci95": ci95_50(cv_m1_acc),
            "model1_unsigned_topology_mcc": round(mean(cv_m1_mcc), 4),
            "model1_unsigned_topology_mcc_ci95": ci95_50(cv_m1_mcc),
            "model1_discordance_f1": round(mean(cv_disc_f1_m1), 4),
            "model1_discordance_f1_ci95": ci95_50(cv_disc_f1_m1),
            "model2_signed_stoichiometric_prop_acc": round(mean(cv_m2_acc), 4),
            "model2_signed_stoichiometric_prop_acc_ci95": ci95_50(cv_m2_acc),
            "model2_signed_stoichiometric_prop_mcc": round(mean(cv_m2_mcc), 4),
            "model2_signed_stoichiometric_prop_mcc_ci95": ci95_50(cv_m2_mcc),
            "model2_discordance_f1": round(mean(cv_disc_f1_m2), 4),
            "model2_discordance_f1_ci95": ci95_50(cv_disc_f1_m2),
        },
        "top_discordant_cosmos_nodes": opp_shared[:25],
    }


# ==============================================================================
# SYSTEM 2: BTK-WT vs T474I vs Kinase-Dead L528W +/- 1h Pirtobrutinib (Science 2024)
# ==============================================================================

def analyze_btk_system(rng):
    print("Analyzing System 2: BTK-WT vs T474I vs Kinase-Dead L528W +/- 1h Pirtobrutinib (Montoya et al., Science 2024)...")
    btk_path = os.path.join(DATA_DIR, "pxd039012_btk/TMT16Plex_PY_Enriched.xlsx")
    rows = load_xlsx_sheet(btk_path, "PeptideGroups")
    hdr, data = rows[0], rows[1:]
    ab_cols = [i for i, c in enumerate(hdr) if c.startswith("Abundances :")]

    total_rows = len(data)
    phospho_q01_rows = 0
    complete_16ch_peptides = 0
    partial_btk_y223 = []

    ch_sums = [0.0] * 16
    # Collapse redundant peptidoforms (missed cleavage, Met oxidation, Asn/Gln deamidation)
    # to unique non-redundant phosphorylation sites by summing raw TMT reporter intensities per site!
    site_raw_intensities = {}
    site_pep_count = {}

    for r in data:
        if len(r) <= 34:
            continue
        mods = r[1]
        try:
            q_perc = float(r[33])
        except ValueError:
            q_perc = 1.0
        if "Phospho" not in mods or q_perc > 0.01:
            continue
        phospho_q01_rows += 1

        vals = []
        for idx_c in ab_cols:
            try:
                v = float(r[idx_c])
                vals.append(v if v > 0 else None)
            except ValueError:
                vals.append(None)

        if all(v is not None for v in vals):
            complete_16ch_peptides += 1
            for j, v in enumerate(vals):
                ch_sums[j] += v
            desc = r[12]
            m_gn = re.search(r"GN=([A-Za-z0-9_-]+)", desc)
            gene = m_gn.group(1) if m_gn else r[8]
            acc_id = r[8].split(";")[0].strip()
            mod_master = r[11] if r[11] else ""
            # Extract localized master-protein phospho coordinates (e.g. Y759); if unlocalized on master,
            # collapse by stripped bare peptide sequence so oxidized/deamidated peptidoforms never double-count!
            phos_coords = []
            for blk in re.findall(r"\d+xPhospho \[([^\]]+)\]", mod_master):
                phos_coords.extend(re.findall(r"[STY]\d+", blk))
            phos_coords = sorted(set(phos_coords))
            bare_seq = re.sub(r"^\[[A-Z-]\][\.]|[\.]\[[A-Z-]\]$", "", r[0])
            site_label = ";".join(phos_coords) if phos_coords else f"pep:{bare_seq}"
            skey = (gene, acc_id, site_label)
            agg = site_raw_intensities.setdefault(skey, [0.0] * 16)
            for j in range(16):
                agg[j] += vals[j]
            site_pep_count[skey] = site_pep_count.get(skey, 0) + 1
        elif "Q06187" in r[8] and "Y223" in r[11]:
            partial_btk_y223.append((r, vals))

    mean_ch_sum = mean(ch_sums)
    ch_cv = std(ch_sums, 1) / mean_ch_sum
    norm_factors = [mean_ch_sum / s for s in ch_sums]

    # Log2 transform normalized site-level intensities across 6 groups (N=16, K=6, df_resid = 10):
    # WT_DMSO [0:2] (n=2), WT_Pirto [2:5] (n=3), T474I_DMSO [5:7] (n=2), T474I_Pirto [7:10] (n=3),
    # L528W_DMSO [10:13] (n=3), L528W_Pirto [13:16] (n=3)
    df_resid = 10
    site_records = []
    s2_pooled_list = []

    for (gene, acc_id, site_lbl), raw_vals in sorted(site_raw_intensities.items()):
        lvals = [math.log2(raw_vals[j] * norm_factors[j]) for j in range(16)]
        g_wtd = lvals[0:2]
        g_wtl = lvals[2:5]
        g_t4d = lvals[5:7]
        g_t4l = lvals[7:10]
        g_lwd = lvals[10:13]
        g_lwl = lvals[13:16]
        groups = [g_wtd, g_wtl, g_t4d, g_t4l, g_lwd, g_lwl]
        ss_res = sum(sum((x - mean(g)) ** 2 for x in g) for g in groups)
        s2 = ss_res / df_resid
        s2_pooled_list.append(s2)

        fc_wt = mean(g_wtl) - mean(g_wtd)
        fc_t4 = mean(g_t4l) - mean(g_t4d)
        site_records.append({
            "gene": gene,
            "accession": acc_id,
            "site": site_lbl,
            "n_peptidoforms_collapsed": site_pep_count[(gene, acc_id, site_lbl)],
            "s2": s2,
            "lvals": lvals,
            "fc_wt_pirto": fc_wt,
            "fc_t474i_pirto": fc_t4,
            "dd_interaction_wt_vs_t474i": fc_wt - fc_t4,
            "fc_l528w_basal_vs_wt": mean(g_lwd) - mean(g_wtd),
            "fc_l528w_pirto": mean(g_lwl) - mean(g_lwd),
            "fc_l528w_pirto_vs_wt_dmso": mean(g_lwl) - mean(g_wtd),
        })

    # Fit Smyth (2004) empirical-Bayes variance prior across all unique non-redundant pY sites
    d0, s0_sq = fit_smyth_prior(s2_pooled_list, df_resid)
    df_post = df_resid + d0

    p_wt_pirto, p_t4_pirto, p_dd_int, p_lw_basal, p_lw_pirto = [], [], [], [], []
    for rec in site_records:
        s2_post = (df_resid * rec["s2"] + d0 * s0_sq) / df_post
        # Contrast SEs:
        # 1-arm Pirto vs DMSO (n=3 vs n=2): sqrt(s2_post * (1/3 + 1/2)) = sqrt(s2_post * 5/6)
        # 2x2 Drug x Genotype Interaction (WT_Pirto - WT_DMSO) - (T474I_Pirto - T474I_DMSO):
        #     variance = s2_post * (1/3 + 1/2 + 1/3 + 1/2) = s2_post * 5/3!
        # L528W_Pirto vs L528W_DMSO (n=3 vs n=3): sqrt(s2_post * 2/3)
        se_56 = math.sqrt(s2_post * (5.0 / 6.0))
        se_dd = math.sqrt(s2_post * (5.0 / 3.0))
        se_23 = math.sqrt(s2_post * (2.0 / 3.0))

        p_wt_pirto.append(student_t_two_sided_p(rec["fc_wt_pirto"] / se_56, df_post))
        p_t4_pirto.append(student_t_two_sided_p(rec["fc_t474i_pirto"] / se_56, df_post))
        p_dd_int.append(student_t_two_sided_p(rec["dd_interaction_wt_vs_t474i"] / se_dd, df_post))
        p_lw_basal.append(student_t_two_sided_p(rec["fc_l528w_basal_vs_wt"] / se_56, df_post))
        p_lw_pirto.append(student_t_two_sided_p(rec["fc_l528w_pirto"] / se_23, df_post))

    q_wt_pirto = bh_fdr(p_wt_pirto)
    q_t4_pirto = bh_fdr(p_t4_pirto)
    q_dd_int = bh_fdr(p_dd_int)
    q_lw_basal = bh_fdr(p_lw_basal)
    q_lw_pirto = bh_fdr(p_lw_pirto)

    for i, rec in enumerate(site_records):
        rec["p_wt_pirto"], rec["q_wt_pirto"] = p_wt_pirto[i], q_wt_pirto[i]
        rec["p_t474i_pirto"], rec["q_t474i_pirto"] = p_t4_pirto[i], q_t4_pirto[i]
        rec["p_dd_interaction"], rec["q_dd_interaction"] = p_dd_int[i], q_dd_int[i]
        rec["p_l528w_basal"], rec["q_l528w_basal"] = p_lw_basal[i], q_lw_basal[i]
        rec["p_l528w_pirto"], rec["q_l528w_pirto"] = p_lw_pirto[i], q_lw_pirto[i]

    # Export full unique-site TSV
    tsv_btk = os.path.join(OUT_DIR, "btk_tmt16_moderated_results.tsv")
    with open(tsv_btk, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene", "accession", "site", "n_peptidoforms",
                    "fc_wt_pirto", "q_wt_pirto", "fc_t474i_pirto", "q_t474i_pirto",
                    "dd_interaction_wt_vs_t474i", "q_dd_interaction",
                    "fc_l528w_basal_vs_wt", "q_l528w_basal", "fc_l528w_pirto", "q_l528w_pirto",
                    "fc_l528w_pirto_vs_wt_dmso"])
        for rec in sorted(site_records, key=lambda x: x["p_wt_pirto"]):
            w.writerow([rec["gene"], rec["accession"], rec["site"], rec["n_peptidoforms_collapsed"],
                        round(rec["fc_wt_pirto"], 4), f"{rec['q_wt_pirto']:.4g}",
                        round(rec["fc_t474i_pirto"], 4), f"{rec['q_t474i_pirto']:.4g}",
                        round(rec["dd_interaction_wt_vs_t474i"], 4), f"{rec['q_dd_interaction']:.4g}",
                        round(rec["fc_l528w_basal_vs_wt"], 4), f"{rec['q_l528w_basal']:.4g}",
                        round(rec["fc_l528w_pirto"], 4), f"{rec['q_l528w_pirto']:.4g}",
                        round(rec["fc_l528w_pirto_vs_wt_dmso"], 4)])

    # Quantify BTK pY223 autophosphorylation (partial channels because L528W + Pirtobrutinib drops below LOD!)
    y223_audit = []
    for r, raw_vals in partial_btk_y223:
        nvals = [(raw_vals[j] * norm_factors[j]) if raw_vals[j] is not None else None for j in range(16)]
        wtd = [math.log2(v) for v in nvals[0:2] if v]
        wtl = [math.log2(v) for v in nvals[2:5] if v]
        t4d = [math.log2(v) for v in nvals[5:7] if v]
        t4l = [math.log2(v) for v in nvals[7:10] if v]
        lwd = [math.log2(v) for v in nvals[10:13] if v]
        lwl = [math.log2(v) for v in nvals[13:16] if v]
        y223_audit.append({
            "seq": r[0],
            "site": r[11],
            "fc_wt_pirto": round(mean(wtl) - mean(wtd), 4) if (wtd and wtl) else None,
            "fc_t474i_pirto": round(mean(t4l) - mean(t4d), 4) if (t4d and t4l) else None,
            "fc_l528w_basal_vs_wt": round(mean(lwd) - mean(wtd), 4) if (wtd and lwd) else None,
            "l528w_pirto_detected_channels": len(lwl),
        })

    # Unique-site bipartite response + formal 2x2 Drug x Genotype interaction counts
    wt_supp = [rec for rec in site_records if rec["q_wt_pirto"] < 0.05 and rec["fc_wt_pirto"] <= -0.5]
    wt_surge = [rec for rec in site_records if rec["q_wt_pirto"] < 0.05 and rec["fc_wt_pirto"] >= 0.5]
    t4_supp = [rec for rec in site_records if rec["q_t474i_pirto"] < 0.05 and rec["fc_t474i_pirto"] <= -0.5]
    t4_surge = [rec for rec in site_records if rec["q_t474i_pirto"] < 0.05 and rec["fc_t474i_pirto"] >= 0.5]
    lw_basal_up = [rec for rec in site_records if rec["q_l528w_basal"] < 0.05 and rec["fc_l528w_basal_vs_wt"] >= 0.5]
    lw_basal_down = [rec for rec in site_records if rec["q_l528w_basal"] < 0.05 and rec["fc_l528w_basal_vs_wt"] <= -0.5]

    dd_sig_surge = [rec for rec in wt_surge if rec["q_dd_interaction"] < 0.05 and rec["dd_interaction_wt_vs_t474i"] > 0]
    dd_sig_supp = [rec for rec in wt_supp if rec["q_dd_interaction"] < 0.05 and rec["dd_interaction_wt_vs_t474i"] < 0]
    unselected_dd_pos = [rec for rec in site_records if rec["q_dd_interaction"] < 0.05 and rec["dd_interaction_wt_vs_t474i"] >= 0.5]
    unselected_dd_neg = [rec for rec in site_records if rec["q_dd_interaction"] < 0.05 and rec["dd_interaction_wt_vs_t474i"] <= -0.5]

    # Disjoint 6-split out-of-sample replicate validation (eliminating regression-to-the-mean!):
    # Discover surge sites on 1 WT_DMSO + 2 WT_Pirto channels; evaluate on held-out 1 WT_DMSO + 1 WT_Pirto vs T474I!
    split_held_wt_means, split_t4_means = [], []
    for d_disc in [0, 1]:
        d_val = 1 - d_disc
        for p_val in [2, 3, 4]:
            p_disc = [j for j in [2, 3, 4] if j != p_val]
            sel = [rec for rec in site_records if (mean([rec["lvals"][j] for j in p_disc]) - rec["lvals"][d_disc]) >= 0.5]
            split_held_wt_means.append(mean([rec["lvals"][p_val] - rec["lvals"][d_val] for rec in sel]))
            split_t4_means.append(mean([rec["fc_t474i_pirto"] for rec in sel]))

    surge_wt_vals = [rec["fc_wt_pirto"] for rec in wt_surge]
    surge_t4_vals = [rec["fc_t474i_pirto"] for rec in wt_surge]
    t_surge_rescue, p_surge_rescue = welch_t_test(surge_wt_vals, surge_t4_vals)
    n_surge_attenuated = sum(1 for rec in wt_surge if abs(rec["fc_t474i_pirto"]) < 0.5 * abs(rec["fc_wt_pirto"]))

    sd_wt_all = std([rec["fc_wt_pirto"] for rec in site_records], 1)
    sd_t4_all = std([rec["fc_t474i_pirto"] for rec in site_records], 1)

    flagship_genes = {"BTK", "PLCG2", "SYK", "MAPK3", "MAPK1", "PTPN11", "PTPN6", "INPP5D", "PRKCD", "LYN", "PAG1", "BCAR1", "PIK3AP1"}
    flagship_btk = [
        {
            "gene": rec["gene"],
            "site": rec["site"],
            "n_peptidoforms": rec["n_peptidoforms_collapsed"],
            "fc_wt_pirto": round(rec["fc_wt_pirto"], 3),
            "q_wt_pirto": rec["q_wt_pirto"],
            "fc_t474i_pirto": round(rec["fc_t474i_pirto"], 3),
            "q_t474i_pirto": rec["q_t474i_pirto"],
            "dd_interaction": round(rec["dd_interaction_wt_vs_t474i"], 3),
            "q_dd_interaction": rec["q_dd_interaction"],
            "fc_l528w_basal": round(rec["fc_l528w_basal_vs_wt"], 3),
            "q_l528w_basal": rec["q_l528w_basal"],
            "fc_l528w_pirto": round(rec["fc_l528w_pirto"], 3),
            "fc_l528w_pirto_vs_wt_dmso": round(rec["fc_l528w_pirto_vs_wt_dmso"], 3),
        }
        for rec in site_records
        if rec["gene"] in flagship_genes and (rec["q_wt_pirto"] < 0.05 or rec["q_l528w_basal"] < 0.05 or "Y551" in rec["site"])
    ]

    return {
        "hygiene_total_rows": total_rows,
        "hygiene_phospho_q01_rows": phospho_q01_rows,
        "hygiene_complete_16ch_peptides": complete_16ch_peptides,
        "hygiene_unique_nonredundant_py_sites": len(site_records),
        "hygiene_channel_sum_cv_pct": round(100.0 * ch_cv, 3),
        "smyth_prior_d0": round(d0, 3),
        "smyth_prior_s0_sq": round(s0_sq, 5),
        "global_sd_log2fc_wt_pirto": round(sd_wt_all, 4),
        "global_sd_log2fc_t474i_pirto": round(sd_t4_all, 4),
        "btk_y223_autophospho_audit": y223_audit,
        "wt_pirto_1h_suppressed_q05_fc05": len(wt_supp),
        "wt_pirto_1h_collateral_surge_q05_fc05": len(wt_surge),
        "t474i_pirto_1h_suppressed_q05_fc05": len(t4_supp),
        "t474i_pirto_1h_surge_q05_fc05": len(t4_surge),
        "l528w_basal_hyperphospho_vs_wt_q05_fc05": len(lw_basal_up),
        "l528w_basal_hypophospho_vs_wt_q05_fc05": len(lw_basal_down),
        "formal_2x2_drug_x_genotype_interaction": {
            "unselected_positive_dd_sites_q05_fc05": len(unselected_dd_pos),
            "unselected_negative_dd_sites_q05_fc05": len(unselected_dd_neg),
            "wt_surge_sites_passing_2x2_q05": f"{len(dd_sig_surge)}/{len(wt_surge)} ({round(100*len(dd_sig_surge)/max(1,len(wt_surge)),1)}%)",
            "wt_suppressed_sites_passing_2x2_q05": f"{len(dd_sig_supp)}/{len(wt_supp)} ({round(100*len(dd_sig_supp)/max(1,len(wt_supp)),1)}%)",
        },
        "gatekeeper_t474i_surge_rescue": {
            "n_wt_unique_surge_sites": len(wt_surge),
            "wt_surge_mean_log2fc": round(mean(surge_wt_vals), 4),
            "wt_surge_ci95": [round(x, 4) for x in bootstrap_ci_mean(surge_wt_vals, 2000, rng)],
            "t474i_mean_log2fc_on_same_sites": round(mean(surge_t4_vals), 4),
            "t474i_ci95": [round(x, 4) for x in bootstrap_ci_mean(surge_t4_vals, 2000, rng)],
            "out_of_sample_6split_heldout_wt_mean": round(mean(split_held_wt_means), 4),
            "out_of_sample_6split_t474i_mean": round(mean(split_t4_means), 4),
            "welch_t_unique_sites": round(t_surge_rescue, 3),
            "welch_p_unique_sites": p_surge_rescue,
            "sites_attenuated_gt50pct_in_t474i": f"{n_surge_attenuated}/{len(wt_surge)} ({round(100*n_surge_attenuated/max(1,len(wt_surge)),1)}%)",
            "binomial_p_attenuation": exact_binomial_two_sided_p(n_surge_attenuated, len(wt_surge), 0.5),
        },
        "flagship_bcr_sites": flagship_btk,
    }


# ==============================================================================
# SYSTEM 3: CDK6 5-Arm Chemical-Genetic Matrix at 3h & 24h (Nat. Commun. 2022)
# ==============================================================================

def analyze_cdk6_system(rng):
    print("Analyzing System 3: CDK6 PROTACs (BSJ-03-123, YKL-06-102) vs Palbociclib, Pomalidomide & Pom+Palb (Ng et al., Nat. Commun. 2022)...")
    mm1s_path = os.path.join(DATA_DIR, "pxd021265_cdk6/MM1S_resultTableS3.xlsx")
    gp = load_xlsx_sheet(mm1s_path, "MM1S_globalproteome")
    gp_hdr, gp_rows = gp[0], gp[1:]
    pp = load_xlsx_sheet(mm1s_path, "MM1S_phosphoproteome")
    pp_hdr, pp_rows = pp[0], pp[1:]

    def fv(s):
        try:
            return float(s)
        except Exception:
            return None

    def p_from_neglog10(s):
        v = fv(s)
        return (10.0 ** (-v)) if v is not None else None

    gp_idx = {c: i for i, c in enumerate(gp_hdr)}
    pp_idx = {c: i for i, c in enumerate(pp_hdr)}

    prot_map = {}
    for r in gp_rows:
        d = {gp_hdr[i]: r[i] for i in range(len(gp_hdr))}
        for g in [x.strip() for x in r[gp_idx["Gene.names"]].split(";") if x.strip()]:
            if g not in prot_map:
                prot_map[g] = d

    # Key global proteins with exact Z-log2FC, nominal p = 10^(-Log.P.Value), and BH adj.P.Val (q)
    key_prot_summary = {}
    for g in ["CDK6", "CDK4", "CDK2", "CDK1", "CCND2", "CDKN1B", "RB1", "RBL1", "RBL2", "IKZF1", "IKZF3", "ZFP91", "CRBN"]:
        if g in prot_map:
            pm = prot_map[g]
            key_prot_summary[g] = {
                "Palb_3h": fv(pm["LogFC.Palb.3h"]),
                "p_Palb_3h": p_from_neglog10(pm["Log.P.Value.Palb.3h"]),
                "q_Palb_3h": fv(pm["adj.P.Val.Palb.3h"]),
                "BSJ_3h": fv(pm["LogFC.BSJ.3h"]),
                "p_BSJ_3h": p_from_neglog10(pm["Log.P.Value.BSJ.3h"]),
                "q_BSJ_3h": fv(pm["adj.P.Val.BSJ.3h"]),
                "Pom_3h": fv(pm["LogFC.Pom.3h"]),
                "Palb_24h": fv(pm["logFC.Palb.24h"]),
                "p_Palb_24h": p_from_neglog10(pm["Log.P.Value.Palb.24h"]),
                "q_Palb_24h": fv(pm["adj.P.Val.Palb.24h"]),
                "BSJ_24h": fv(pm["logFC.BSJ.24h"]),
                "p_BSJ_24h": p_from_neglog10(pm["Log.P.Value.BSJ.24h"]),
                "q_BSJ_24h": fv(pm["adj.P.Val.BSJ.24h"]),
                "YKL_24h": fv(pm["logFC.YKL.24h"]),
                "p_YKL_24h": p_from_neglog10(pm["Log.P.Value.YKL.24h"]),
                "q_YKL_24h": fv(pm["adj.P.Val.YKL.24h"]),
                "Pom_24h": fv(pm["logFC.Pom.24h"]),
                "Pom_Palb_24h": fv(pm["logFC.Pom_Palb.24h"]),
                "p_Pom_Palb_24h": p_from_neglog10(pm["Log.P.Value.Pom_Palb.24h"]),
                "q_Pom_Palb_24h": fv(pm["adj.P.Val.Pom_Palb.24h"]),
            }

    # Pass 1: Estimate empirical OLS slope beta_arm in Z_phospho = alpha + beta_arm * Z_protein across all matched Class I sites!
    # Because global and phosphoproteomes were separately median-MAD standardized into Z-scores, beta_24h = 0.31-0.39 (NOT 1.00!).
    arm_pairs = {k: ([], []) for k in ["Palb_3h", "BSJ_3h", "Palb_24h", "BSJ_24h", "Pom_24h", "YKL_24h", "Pom_Palb_24h"]}
    gp_col_map = {
        "Palb_3h": "LogFC.Palb.3h", "BSJ_3h": "LogFC.BSJ.3h",
        "Palb_24h": "logFC.Palb.24h", "BSJ_24h": "logFC.BSJ.24h",
        "Pom_24h": "logFC.Pom.24h", "YKL_24h": "logFC.YKL.24h", "Pom_Palb_24h": "logFC.Pom_Palb.24h",
    }
    for r in pp_rows:
        loc = fv(r[pp_idx["Localization.prob"]])
        if loc is None or loc < 0.75:
            continue
        gene = r[pp_idx["Gene"]].split(";")[0].strip()
        if gene not in prot_map:
            continue
        pm = prot_map[gene]
        for arm, gp_c in gp_col_map.items():
            pv = fv(r[pp_idx[f"logFC.{arm}"]])
            gv = fv(pm[gp_c])
            if pv is not None and gv is not None:
                arm_pairs[arm][0].append(gv)
                arm_pairs[arm][1].append(pv)

    ols_betas = {arm: round(ols_slope(xs, ys), 4) for arm, (xs, ys) in arm_pairs.items()}

    # Pass 2: Evaluate primary PSP CDK6 substrates, acute 3h shifts, and scale-calibrated / abundance-invariant 24h sites
    class1_total = 0
    psp_cdk6_3h_palb, psp_cdk6_3h_bsj, psp_cdk6_3h_pom = [], [], []
    psp_cdk6_24h_palb, psp_cdk6_24h_bsj, psp_cdk6_24h_pompalb = [], [], []
    psp_details = []

    reg_3h_palb, reg_3h_bsj = [], []
    palb_spec_3h = []
    matched_24h_count = 0
    ols_discordant_24h = []
    abundance_invariant_raw_flip_24h = []
    naive_1to1_subtraction_count = 0

    for r in pp_rows:
        loc = fv(r[pp_idx["Localization.prob"]])
        if loc is None or loc < 0.75:
            continue
        class1_total += 1
        sid = r[pp_idx["ID"]]
        gene = r[pp_idx["Gene"]].split(";")[0].strip()
        is_psp = (r[pp_idx["CDK6.substrate.phosphosite.plus"]] == "+")

        p3_palb = fv(r[pp_idx["logFC.Palb_3h"]])
        p3_bsj = fv(r[pp_idx["logFC.BSJ_3h"]])
        p3_pom = fv(r[pp_idx["logFC.Pom_3h"]])
        q3_palb = fv(r[pp_idx["adj.P.Val.Palb_3h"]])
        q3_bsj = fv(r[pp_idx["adj.P.Val.BSJ_3h"]])

        p24_palb = fv(r[pp_idx["logFC.Palb_24h"]])
        p24_bsj = fv(r[pp_idx["logFC.BSJ_24h"]])
        p24_pom = fv(r[pp_idx["logFC.Pom_24h"]])
        p24_ykl = fv(r[pp_idx["logFC.YKL_24h"]])
        p24_pp = fv(r[pp_idx["logFC.Pom_Palb_24h"]])
        q24_palb = fv(r[pp_idx["adj.P.Val.Palb_24h"]])
        q24_bsj = fv(r[pp_idx["adj.P.Val.BSJ_24h"]])

        if is_psp and None not in (p3_palb, p3_bsj, p3_pom, p24_palb, p24_bsj, p24_pp):
            psp_cdk6_3h_palb.append(p3_palb)
            psp_cdk6_3h_bsj.append(p3_bsj)
            psp_cdk6_3h_pom.append(p3_pom)
            psp_cdk6_24h_palb.append(p24_palb)
            psp_cdk6_24h_bsj.append(p24_bsj)
            psp_cdk6_24h_pompalb.append(p24_pp)
            psp_details.append({
                "id": sid,
                "gene": gene,
                "Palb_3h": round(p3_palb, 3),
                "BSJ_3h": round(p3_bsj, 3),
                "Pom_3h": round(p3_pom, 3),
                "Palb_24h": round(p24_palb, 3),
                "BSJ_24h": round(p24_bsj, 3),
                "Pom_Palb_24h": round(p24_pp, 3),
            })

        if None not in (p3_palb, p3_bsj, p3_pom):
            if (q3_palb is not None and q3_palb < 0.10) or (q3_bsj is not None and q3_bsj < 0.10):
                reg_3h_palb.append(p3_palb)
                reg_3h_bsj.append(p3_bsj)
                if q3_palb is not None and q3_palb < 0.05 and abs(p3_palb) >= 2.0 and abs(p3_bsj) < 0.8 and abs(p3_pom) < 1.5:
                    palb_spec_3h.append({
                        "id": sid, "gene": gene,
                        "Palb_3h": round(p3_palb, 3), "BSJ_3h": round(p3_bsj, 3),
                        "Pom_3h": round(p3_pom, 3), "q_Palb_3h": q3_palb,
                    })

        if gene in prot_map and None not in (p24_palb, p24_bsj, p24_pom, p24_pp):
            pm = prot_map[gene]
            g24_palb = fv(pm["logFC.Palb.24h"])
            g24_bsj = fv(pm["logFC.BSJ.24h"])
            g24_pom = fv(pm["logFC.Pom.24h"])
            g24_ykl = fv(pm["logFC.YKL.24h"])
            g24_pp = fv(pm["logFC.Pom_Palb.24h"])
            if None not in (g24_palb, g24_bsj, g24_pom, g24_pp):
                matched_24h_count += 1
                sig24 = (q24_palb is not None and q24_palb < 0.05) or (q24_bsj is not None and q24_bsj < 0.05)

                # Naive 1:1 subtraction count retained solely for methodological comparison audit
                s_naive_palb = p24_palb - g24_palb
                s_naive_bsj = p24_bsj - g24_bsj
                s_naive_pom = p24_pom - g24_pom
                if sig24 and abs(s_naive_pom) < 1.5 and s_naive_palb * s_naive_bsj < 0 and abs(s_naive_palb) >= 1.0 and abs(s_naive_bsj) >= 1.0 and abs(s_naive_bsj - s_naive_palb) >= 2.5:
                    naive_1to1_subtraction_count += 1

                # (A) Scale-Calibrated Empirical OLS Residualized Stoichiometry: R = Z_phospho - beta_arm * Z_protein
                r_palb = p24_palb - ols_betas["Palb_24h"] * g24_palb
                r_bsj = p24_bsj - ols_betas["BSJ_24h"] * g24_bsj
                r_pom = p24_pom - ols_betas["Pom_24h"] * g24_pom
                r_pp = p24_pp - ols_betas["Pom_Palb_24h"] * g24_pp
                r_ykl = (p24_ykl - ols_betas["YKL_24h"] * g24_ykl) if (p24_ykl is not None and g24_ykl is not None) else None

                if sig24 and abs(r_pom) < 1.5 and r_palb * r_bsj < 0 and abs(r_palb) >= 1.0 and abs(r_bsj) >= 1.0 and abs(r_bsj - r_palb) >= 2.5:
                    ols_discordant_24h.append({
                        "id": sid,
                        "gene": gene,
                        "ols_resid_Palb_24h": round(r_palb, 3),
                        "ols_resid_BSJ_24h": round(r_bsj, 3),
                        "ols_resid_Pom_24h": round(r_pom, 3),
                        "ols_resid_PomPalb_24h": round(r_pp, 3),
                        "ols_resid_YKL_24h": round(r_ykl, 3) if r_ykl is not None else None,
                        "raw_phospho_Palb_24h": round(p24_palb, 3),
                        "raw_phospho_BSJ_24h": round(p24_bsj, 3),
                        "raw_phospho_PomPalb_24h": round(p24_pp, 3),
                        "raw_phospho_YKL_24h": round(p24_ykl, 3) if p24_ykl is not None else None,
                        "prot_Palb_24h": round(g24_palb, 3),
                        "prot_BSJ_24h": round(g24_bsj, 3),
                        "q_phospho_Palb_24h": q24_palb,
                        "q_phospho_BSJ_24h": q24_bsj,
                        "abundance_invariant_raw_flip": bool(abs(g24_palb) < 2.0 and abs(g24_bsj) < 2.0 and p24_palb * p24_bsj < 0),
                    })

                if sig24 and abs(g24_palb) < 2.0 and abs(g24_bsj) < 2.0 and abs(p24_pom) < 1.5 and p24_palb * p24_bsj < 0 and abs(p24_palb) >= 0.8 and abs(p24_bsj) >= 0.8 and abs(p24_bsj - p24_palb) >= 2.5:
                    abundance_invariant_raw_flip_24h.append(sid)

    ols_discordant_24h.sort(key=lambda x: abs(x["ols_resid_BSJ_24h"] - x["ols_resid_Palb_24h"]), reverse=True)
    tsv_cdk6 = os.path.join(OUT_DIR, "cdk6_mm1s_discordance_results.tsv")
    with open(tsv_cdk6, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id", "gene", "ols_resid_Palb_24h", "ols_resid_BSJ_24h", "ols_resid_Pom_24h",
                    "ols_resid_PomPalb_24h", "ols_resid_YKL_24h", "raw_phospho_Palb_24h", "raw_phospho_BSJ_24h",
                    "prot_Palb_24h", "prot_BSJ_24h", "q_phospho_Palb_24h", "q_phospho_BSJ_24h", "abundance_invariant_raw_flip"])
        for x in ols_discordant_24h:
            w.writerow([x["id"], x["gene"], x["ols_resid_Palb_24h"], x["ols_resid_BSJ_24h"], x["ols_resid_Pom_24h"],
                        x["ols_resid_PomPalb_24h"], x["ols_resid_YKL_24h"], x["raw_phospho_Palb_24h"], x["raw_phospho_BSJ_24h"],
                        x["prot_Palb_24h"], x["prot_BSJ_24h"], x["q_phospho_Palb_24h"], x["q_phospho_BSJ_24h"],
                        int(x["abundance_invariant_raw_flip"])])

    return {
        "hygiene_global_proteins": len(gp_rows),
        "hygiene_total_phosphosites": len(pp_rows),
        "hygiene_class1_phosphosites": class1_total,
        "hygiene_protein_matched_class1_24h": matched_24h_count,
        "normalization_unit_note": "Separately median-MAD standardized Z-scores on global proteome and phosphoproteome (Ng et al., Nat. Commun. 2022)",
        "empirical_ols_zphospho_on_zprotein_slopes": ols_betas,
        "key_global_proteins": key_prot_summary,
        "psp_cdk6_primary_substrates": {
            "n_class1_sites": len(psp_details),
            "mean_Palb_3h": round(mean(psp_cdk6_3h_palb), 3),
            "mean_BSJ_3h": round(mean(psp_cdk6_3h_bsj), 3),
            "mean_Pom_3h": round(mean(psp_cdk6_3h_pom), 3),
            "pearson_r_3h_Palb_vs_BSJ": round(pearson_r(psp_cdk6_3h_palb, psp_cdk6_3h_bsj), 4),
            "mean_Palb_24h": round(mean(psp_cdk6_24h_palb), 3),
            "mean_BSJ_24h": round(mean(psp_cdk6_24h_bsj), 3),
            "mean_PomPalb_24h": round(mean(psp_cdk6_24h_pompalb), 3),
            "pearson_r_24h_Palb_vs_BSJ": round(pearson_r(psp_cdk6_24h_palb, psp_cdk6_24h_bsj), 4),
            "sites": psp_details,
        },
        "acute_3h_regulated_concordance": {
            "n_regulated_fdr10": len(reg_3h_palb),
            "pearson_r_3h": round(pearson_r(reg_3h_palb, reg_3h_bsj), 4),
            "palbociclib_selective_3h_sites": palb_spec_3h,
        },
        "scale_calibrated_stoichiometric_discordance_24h": {
            "naive_uncalibrated_1to1_count_for_audit": naive_1to1_subtraction_count,
            "n_ols_calibrated_opposite_sign_sites": len(ols_discordant_24h),
            "n_strict_abundance_invariant_raw_flip_sites": len(abundance_invariant_raw_flip_24h),
            "abundance_invariant_ids": abundance_invariant_raw_flip_24h,
            "sites": ols_discordant_24h,
        },
    }


def main():
    rng = random.Random(20261113)
    akt_res = analyze_akt_system(rng)
    btk_res = analyze_btk_system(rng)
    cdk6_res = analyze_cdk6_system(rng)

    summary = {
        "step": "Step 2B (v2 Reviewer-Hardened) - Empirical Validation of Inhibitor-Degrader Discordance & Non-Catalytic Scaffolding",
        "theorems_tested": ["Theorem 1(1) vs 1(3)", "Theorem 2", "Theorem 2b", "Theorem 4 (4.1, 4.2, 4.3)"],
        "system1_akt_iny05040_vs_gdc0068": akt_res,
        "system2_btk_wt_t474i_l528w_pirtobrutinib": btk_res,
        "system3_cdk6_bsj03123_palbociclib_pom": cdk6_res,
    }

    out_json = os.path.join(OUT_DIR, "step2b_summary_metrics.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved complete Reviewer-Hardened Step 2B v2 metrics to {out_json}")


if __name__ == "__main__":
    main()
