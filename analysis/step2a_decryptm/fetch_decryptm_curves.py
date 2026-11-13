#!/usr/bin/env python3
"""
Targeted HTTP Range downloader for processed decryptM (PXD037285) dose-response
curve tables (.txt / .toml), skipping multi-hundred-MB PDF plot bundles.

All decompression, CRC32 verification, parsing, and modeling are performed
offline in subsequent sandboxed scripts.
"""
import json
import os
import re
import struct
import sys
import urllib.request

BASE_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/03/PXD037285"
ARCHIVES = [
    "10_Kinase_Inhibitors_Curves.zip",
    "Combination_Treatments_Selumetinib_MK2206_Curves.zip",
    "BCRABL_Inhibitors_Curves.zip",
    "Dasatinib_Triplicates_Curves.zip",
    "SHP099_Inhibitor_Curves.zip",
    "3_EGFR_Inhibitors_Curves.zip",
    "HER2_Inhibitors_Curves.zip",
]

OUT_DIR = "data/decryptm/slices"
os.makedirs(OUT_DIR, exist_ok=True)


def fetch_range(url: str, range_header: str, timeout: int = 180):
    last_err = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(
                url, headers={"Range": range_header, "User-Agent": "Python-urllib/3"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                content_range = resp.headers.get("Content-Range", "")
                data = resp.read()
                return data, content_range
        except Exception as err:
            last_err = err
            print(f"    [WARN] attempt {attempt+1}/3 failed: {err}", flush=True)
    raise last_err


def parse_central_directory(tail_buf: bytes, total_size: int):
    eocd_pos = tail_buf.rfind(b"PK\x05\x06")
    if eocd_pos < 0:
        raise RuntimeError("EOCD signature not found in tail buffer")
    (_, _, _, total_entries, cd_size, cd_offset, _) = struct.unpack(
        "<HHHHIIH", tail_buf[eocd_pos + 4 : eocd_pos + 22]
    )
    tail_start = total_size - len(tail_buf)
    if cd_offset < tail_start:
        return None, (cd_offset, cd_size)
    pos = cd_offset - tail_start
    end = pos + cd_size
    entries = []
    while pos < end and tail_buf[pos : pos + 4] == b"PK\x01\x02":
        (
            ver_made, ver_need, flags, comp, mod_t, mod_d, crc, csize, usize,
            fn_len, ex_len, cm_len, disk_st, iattr, eattr, lhoff
        ) = struct.unpack("<HHHHHHIIIHHHHHII", tail_buf[pos + 4 : pos + 46])
        fn = tail_buf[pos + 46 : pos + 46 + fn_len].decode("utf-8", errors="replace")
        entries.append({
            "filename": fn,
            "compression": comp,
            "crc32": crc,
            "compressed_size": csize,
            "uncompressed_size": usize,
            "local_header_offset": lhoff,
        })
        pos += 46 + fn_len + ex_len + cm_len
    return entries, None


def process_archive(archive_name: str):
    url = f"{BASE_URL}/{archive_name}"
    stem = archive_name[:-4]
    arch_dir = os.path.join(OUT_DIR, stem)
    os.makedirs(arch_dir, exist_ok=True)
    manifest_path = os.path.join(arch_dir, "manifest.json")

    print(f"\n=== Inspecting {archive_name} ===", flush=True)
    tail_buf, cr = fetch_range(url, "bytes=-262144")
    m = re.search(r"/(\d+)$", cr)
    if not m:
        raise RuntimeError(f"Could not parse total size from Content-Range: {cr}")
    total_size = int(m.group(1))

    entries, need_cd = parse_central_directory(tail_buf, total_size)
    if entries is None:
        cd_offset, cd_size = need_cd
        cd_buf, _ = fetch_range(url, f"bytes={cd_offset}-{total_size - 1}")
        entries, _ = parse_central_directory(cd_buf, total_size)

    # Filter strictly for Phosphoproteome / PTMs curve tables and TOML/normalization files (skip PDFs and Fullproteome if huge)
    wanted = []
    for e in entries:
        fn = e["filename"]
        low = fn.lower()
        if e["uncompressed_size"] == 0 or low.endswith(".pdf"):
            continue
        if "fullproteome" in low or "ubiquitinome" in low:
            continue
        if low.endswith((".txt", ".tsv", ".toml", ".csv")):
            wanted.append(e)

    manifest = {
        "archive": archive_name,
        "url": url,
        "total_size": total_size,
        "all_entries_count": len(entries),
        "wanted_entries": wanted,
    }
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)

    for e in wanted:
        fn = e["filename"]
        safe_name = fn.replace("/", "__")
        out_bin = os.path.join(arch_dir, safe_name + ".deflate")
        csize = e["compressed_size"]
        lhoff = e["local_header_offset"]
        # Local file header is 30 bytes + filename + extra field (typically < 512 bytes)
        pad = 512 + len(fn.encode("utf-8"))
        end_byte = min(total_size - 1, lhoff + csize + pad)
        expected_min = csize + 30 + len(fn)

        if os.path.exists(out_bin) and os.path.getsize(out_bin) >= expected_min:
            print(f"  [SKIP] {fn} ({csize/1e6:.2f} MB already present)", flush=True)
            continue

        print(f"  [GET ] {fn} ({csize/1e6:.2f} MB compressed -> {e['uncompressed_size']/1e6:.2f} MB)...", flush=True)
        raw_slice, _ = fetch_range(url, f"bytes={lhoff}-{end_byte}", timeout=300)
        with open(out_bin, "wb") as f:
            f.write(raw_slice)


def search_akt_pride():
    queries = ["Ipatasertib", "Capivasertib", "GSK690693", "MK-2206", "MK2206"]
    results = {}
    for q in queries:
        u = f"https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword={q}&pageSize=20"
        try:
            req = urllib.request.Request(u, headers={"User-Agent": "Python-urllib/3"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                items = data if isinstance(data, list) else data.get("_embedded", {}).get("compactprojects", [])
                results[q] = [
                    {
                        "accession": it.get("accession"),
                        "title": it.get("title"),
                        "submissionDate": it.get("submissionDate"),
                    }
                    for it in items
                ]
        except Exception as exc:
            results[q] = [{"error": str(exc)}]
    with open("data/decryptm/pride_akt_search.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved data/decryptm/pride_akt_search.json", flush=True)


def main():
    for arch in ARCHIVES:
        process_archive(arch)
    search_akt_pride()
    print("\nAll targeted decryptM curve slices downloaded successfully.", flush=True)


if __name__ == "__main__":
    main()
