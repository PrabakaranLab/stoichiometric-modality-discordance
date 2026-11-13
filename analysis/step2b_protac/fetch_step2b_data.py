#!/usr/bin/env python3
"""
Reproducibly fetches public raw/processed Step 2B tables directly from primary archives:
1. Zenodo 10510991 & OSF 3ay2w/mx4u3: AKT Degrader (INY-05-040) vs. GDC-0068 (Erickson et al., Sci. Signal. 2024)
2. PRIDE PXD039012: BTK-WT, BTK-T474I, BTK-L528W +/- 1h Pirtobrutinib TMT16-plex pY (Montoya et al., Science 2024)
3. PRIDE PXD021265: 5-Arm CDK6 PROTAC vs. Palbociclib Global & Phosphoproteome (Ng et al., Nat. Commun. 2022)
"""

import json
import os
import struct
import urllib.request
import zlib

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WS_DATA = os.path.join(ROOT_DIR, "data", "step2b_protac")

for sub in ("pxd039012_btk", "pxd021265_cdk6", "zenodo10510991_akt"):
    os.makedirs(os.path.join(WS_DATA, sub), exist_ok=True)


def fetch_bytes(url, start=None, end=None, tail=None, timeout=60):
    headers = {"User-Agent": "Mozilla/5.0 (ScienceResearch/1.0)"}
    if tail is not None:
        headers["Range"] = f"bytes=-{tail}"
    elif start is not None and end is not None:
        headers["Range"] = f"bytes={start}-{end}"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def get_remote_zip_cd(url):
    tail_bytes = fetch_bytes(url, tail=524288)
    eocd_pos = tail_bytes.rfind(b"PK\x05\x06")
    if eocd_pos < 0:
        raise RuntimeError(f"EOCD not found for {url}")
    cd_size = struct.unpack_from("<I", tail_bytes, eocd_pos + 12)[0]
    cd_offset = struct.unpack_from("<I", tail_bytes, eocd_pos + 16)[0]
    if cd_size <= eocd_pos:
        cd_buf = tail_bytes[eocd_pos - cd_size : eocd_pos]
    else:
        cd_buf = fetch_bytes(url, start=cd_offset, end=cd_offset + cd_size - 1)
    pos = 0
    entries = {}
    while pos + 46 <= len(cd_buf):
        if cd_buf[pos : pos + 4] != b"PK\x01\x02":
            break
        comp_method = struct.unpack_from("<H", cd_buf, pos + 10)[0]
        comp_sz, uncomp_sz, fn_len, ex_len, cm_len = struct.unpack_from("<IIHHH", cd_buf, pos + 20)
        local_off = struct.unpack_from("<I", cd_buf, pos + 42)[0]
        fname = cd_buf[pos + 46 : pos + 46 + fn_len].decode("utf-8", errors="replace")
        entries[fname] = (comp_method, comp_sz, uncomp_sz, local_off)
        pos += 46 + fn_len + ex_len + cm_len
    return entries


def extract_zip_entry(url, entry_tuple, out_path):
    comp_method, comp_sz, uncomp_sz, local_off = entry_tuple
    end_byte = local_off + 30 + 1024 + comp_sz
    buf = fetch_bytes(url, start=local_off, end=end_byte)
    if buf[:4] != b"PK\x03\x04":
        raise RuntimeError(f"Bad local header magic at {local_off}")
    lh_method = struct.unpack_from("<H", buf, 8)[0]
    fn_len, ex_len = struct.unpack_from("<HH", buf, 26)
    data_start = 30 + fn_len + ex_len
    payload = buf[data_start : data_start + comp_sz]
    raw = payload if lh_method == 0 else zlib.decompress(payload, -15)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "wb") as f:
        f.write(raw)
    return len(raw)


def main():
    # 1. PRIDE PXD039012 (BTK TMT16-plex pY)
    print("=== 1. Downloading PRIDE PXD039012 TMT16Plex_PY_Enriched.xlsx ===")
    dst_btk = os.path.join(WS_DATA, "pxd039012_btk", "TMT16Plex_PY_Enriched.xlsx")
    if not os.path.exists(dst_btk):
        b = fetch_bytes("https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/12/PXD039012/TMT16Plex_PY_Enriched.xlsx")
        with open(dst_btk, "wb") as f:
            f.write(b)
        print(f"  Saved {dst_btk} ({len(b)/1024:.1f} KB)")

    # 2. Zenodo 10510991 & OSF 3ay2w (AKT Degrader INY-05-040 vs. GDC-0068)
    print("=== 2. Extracting Zenodo 10510991 & OSF 3ay2w (AKT Degrader vs. GDC-0068) ===")
    akt_dir = os.path.join(WS_DATA, "zenodo10510991_akt")
    z_url_02 = "https://zenodo.org/api/records/10510991/files/02_COSMOS_network_analysis_code_for_publication.zip/content"
    for fn, info in get_remote_zip_cd(z_url_02).items():
        if "__MACOSX" in fn or "/." in fn or ".Rproj.user" in fn:
            continue
        if fn.endswith((".Rmd", ".csv", ".R")):
            rel = fn.split("COSMOS_network_analysis_code_for_publication/", 1)[-1]
            out_p = os.path.join(akt_dir, "cosmos_analysis", rel)
            if not os.path.exists(out_p):
                extract_zip_entry(z_url_02, info, out_p)

    z_url_01 = "https://zenodo.org/api/records/10510991/files/01_COSMOS_setup.zip/content"
    for fn, info in get_remote_zip_cd(z_url_01).items():
        if "__MACOSX" in fn or "/." in fn or fn.endswith(".bin"):
            continue
        if fn.endswith((".xlsx", ".csv", ".R", ".sh")):
            rel = fn.split("COSMOS_setup/", 1)[-1]
            out_p = os.path.join(akt_dir, "cosmos_setup", rel)
            if not os.path.exists(out_p):
                extract_zip_entry(z_url_01, info, out_p)

    children = json.loads(fetch_bytes("https://api.osf.io/v2/nodes/3ay2w/children/").decode("utf-8"))
    for ch in children.get("data", []):
        cid = ch.get("id")
        flist = json.loads(fetch_bytes(f"https://api.osf.io/v2/nodes/{cid}/files/osfstorage/").decode("utf-8"))
        for fitem in flist.get("data", []):
            fa = fitem.get("attributes", {})
            fname = fa.get("name", "")
            fsz = fa.get("size") or 0
            dl = fitem.get("links", {}).get("download", "")
            if fa.get("kind") == "file" and fsz < 25_000_000 and fname.lower().endswith((".csv", ".tsv", ".txt", ".xlsx")):
                out_osf = os.path.join(akt_dir, f"osf_{cid}_{fname}")
                if not os.path.exists(out_osf):
                    with open(out_osf, "wb") as wf:
                        wf.write(fetch_bytes(dl, timeout=60))

    # 3. PRIDE PXD021265 (CDK6 5-Arm MM1.S Matrix)
    print("=== 3. Downloading PRIDE PXD021265 MM1S_resultTableS3.xlsx ===")
    cdk6_dir = os.path.join(WS_DATA, "pxd021265_cdk6")
    for fname in ("MM1S_resultTableS3.xlsx", "MM1S_global_mqpar.xml", "MM1S_phospho_mqpar.xml"):
        out_p = os.path.join(cdk6_dir, fname)
        if not os.path.exists(out_p):
            url = f"https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/12/PXD021265/{fname}"
            with open(out_p, "wb") as f:
                f.write(fetch_bytes(url, timeout=90))

    print("Step 2B public datasets ready.")


if __name__ == "__main__":
    main()
