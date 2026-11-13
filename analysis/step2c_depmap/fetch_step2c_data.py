#!/usr/bin/env python3
"""
Reproducibly fetches public Step 2C multi-omic and pan-cancer screening matrices:
1. OSF us45v: AstraZeneca/Horizon 302-line Day-0-calibrated AKT Modality Screen (25,254 raw wells)
2. DepMap 24Q2 Public (Figshare+ 25880521): Chronos CRISPR, RNA-seq TPM, Somatic Mutations, Model metadata
3. PRISM Repurposing 20Q2 (Figshare 20564034): Secondary dose-response curve parameters & treatment metadata
4. Sanger ProCan DIA-MS Proteomics (Cell Model Passports) & Broad CCLE TMT-MS / RPPA (Bioconductor ExperimentHub)
"""

import gzip
import os
import sqlite3
import tempfile
import urllib.request

UA = {"User-Agent": "Mozilla/5.0 (ScienceResearch/1.0)"}
ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WS = os.path.join(ROOT_DIR, "data", "step2c_depmap")

for sub in ("osf_us45v_akt_screen", "depmap_24q2", "prism_20q2", "proteomics"):
    os.makedirs(os.path.join(WS, sub), exist_ok=True)


def download_stream(url, out_path, timeout=180):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 1000:
        return
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r, open(out_path, "wb") as wf:
        while True:
            ch = r.read(1024 * 1024)
            if not ch:
                break
            wf.write(ch)
    print(f"  Saved {os.path.basename(out_path)} ({os.path.getsize(out_path)/1e6:.2f} MB)")


def main():
    print("=== 1. Fetching OSF us45v Pan-Cancer AKT Screen Raw Wells & Metadata ===")
    osf_files = [
        ("R20320_Cell_Line_Panel.xlsx", "https://osf.io/download/b3nuz/"),
        ("R20320_Compound_Panel.xlsx", "https://osf.io/download/62cdf24b1bb7a514841f3bb2/"),
        ("R20320_Single_Agent_Data_GDC0068_Degraders_GI50_IC50_final.xlsx", "https://osf.io/download/vu7ek/"),
        ("Raw_data_GI_normalisation.xlsx", "https://osf.io/download/qvtwx/"),
    ]
    for fn, url in osf_files:
        download_stream(url, os.path.join(WS, "osf_us45v_akt_screen", fn))

    print("=== 2. Fetching Bioconductor ExperimentHub CCLE RPPA (EH3083) & TMT-MS (EH3459) ===")
    eh_db_url = "https://experimenthub.bioconductor.org/metadata/experimenthub.sqlite3"
    with tempfile.NamedTemporaryFile(suffix=".sqlite3", delete=False) as tf:
        db_path = tf.name
    try:
        download_stream(eh_db_url, db_path, timeout=90)
        conn = sqlite3.connect(db_path)
        cur = conn.cursor()
        cur.execute("""
            SELECT r.ah_id, rp.id
            FROM resources r
            JOIN rdatapaths rp ON r.id = rp.resource_id
            WHERE r.ah_id IN ('EH3083', 'EH3459')
        """)
        eh_map = dict(cur.fetchall())
        conn.close()
        if "EH3083" in eh_map:
            download_stream(f"https://experimenthub.bioconductor.org/fetch/{eh_map['EH3083']}", os.path.join(WS, "proteomics", "EH3083_CCLE_RPPA.rda"))
        if "EH3459" in eh_map:
            download_stream(f"https://experimenthub.bioconductor.org/fetch/{eh_map['EH3459']}", os.path.join(WS, "proteomics", "EH3459_CCLE_MS_proteomics.rda"))
    finally:
        if os.path.exists(db_path):
            os.remove(db_path)

    print("=== 3. Fetching Sanger Cell Model Passports ProCan DIA-MS Proteomics ===")
    download_stream("https://cog.sanger.ac.uk/cmp/download/Proteomics_20221214.zip", os.path.join(WS, "proteomics", "ProCan_proteomics.zip"))

    print("=== 4. Streaming DepMap 24Q2 & PRISM 20Q2 Matrices ===")
    direct_files = [
        (os.path.join(WS, "depmap_24q2", "Model.csv"), "https://ndownloader.figshare.com/files/46500415", False),
        (os.path.join(WS, "depmap_24q2", "OmicsSomaticMutationsMatrixHotspot.csv"), "https://ndownloader.figshare.com/files/46500382", False),
        (os.path.join(WS, "prism_20q2", "secondary_treatment_info.csv"), "https://ndownloader.figshare.com/files/20237715", False),
        (os.path.join(WS, "prism_20q2", "secondary_cell_line_info.csv"), "https://ndownloader.figshare.com/files/20237718", False),
        (os.path.join(WS, "depmap_24q2", "CRISPRGeneEffect.csv.gz"), "https://ndownloader.figshare.com/files/46489063", True),
        (os.path.join(WS, "depmap_24q2", "OmicsSomaticMutationsMatrixDamaging.csv.gz"), "https://ndownloader.figshare.com/files/46500376", True),
        (os.path.join(WS, "depmap_24q2", "OmicsExpressionProteinCodingGenesTPMLogp1.csv.gz"), "https://ndownloader.figshare.com/files/46490878", True),
        (os.path.join(WS, "prism_20q2", "secondary_curve_params.csv.gz"), "https://ndownloader.figshare.com/files/36794595", True),
    ]
    for out_p, url, compress_gz in direct_files:
        if os.path.exists(out_p) and os.path.getsize(out_p) > 50_000:
            continue
        if not compress_gz:
            download_stream(url, out_p, timeout=180)
        else:
            tmp_p = out_p + ".part"
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=300) as resp, gzip.open(tmp_p, "wb", compresslevel=4) as gz_out:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    gz_out.write(chunk)
            os.replace(tmp_p, out_p)
            print(f"  Streamed & compressed {os.path.basename(out_p)} ({os.path.getsize(out_p)/1e6:.2f} MB)")

    print("Step 2C public datasets ready.")


if __name__ == "__main__":
    main()
