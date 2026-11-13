#!/usr/bin/env python3
"""
Sandbox-only unpacker, CRC32 integrity verifier, and data-hygiene auditor
for targeted decryptM (PXD037285) dose-response curve slices.
"""
import csv
import json
import os
import struct
import zlib

SLICE_ROOT = "data/decryptm/slices"
EXTRACT_ROOT = "data/decryptm/extracted"
os.makedirs(EXTRACT_ROOT, exist_ok=True)


def unpack_all():
    summary = []
    if not os.path.exists(SLICE_ROOT):
        print("No slices directory found.")
        return summary

    for arch_stem in sorted(os.listdir(SLICE_ROOT)):
        arch_dir = os.path.join(SLICE_ROOT, arch_stem)
        mpath = os.path.join(arch_dir, "manifest.json")
        if not os.path.isfile(mpath):
            continue
        with open(mpath) as f:
            manifest = json.load(f)

        out_arch = os.path.join(EXTRACT_ROOT, arch_stem)
        os.makedirs(out_arch, exist_ok=True)

        for e in manifest.get("wanted_entries", []):
            fn = e["filename"]
            safe_name = fn.replace("/", "__")
            in_bin = os.path.join(arch_dir, safe_name + ".deflate")
            out_file = os.path.join(out_arch, safe_name)

            if not os.path.exists(in_bin):
                print(f"[MISSING] {in_bin}")
                continue

            if os.path.exists(out_file) and os.path.getsize(out_file) == e["uncompressed_size"]:
                summary.append((arch_stem, fn, out_file, e["uncompressed_size"], True))
                continue

            with open(in_bin, "rb") as f:
                buf = f.read()

            if buf[:4] != b"PK\x03\x04":
                raise RuntimeError(f"Invalid ZIP local header in {in_bin}: {buf[:4]!r}")

            *_, lfn_len, lex_len = struct.unpack("<HHHHHIIIHH", buf[4:30])
            start = 30 + lfn_len + lex_len
            csize = e["compressed_size"]
            comp_bytes = buf[start : start + csize]

            if e["compression"] == 8:
                raw = zlib.decompress(comp_bytes, -15)
            elif e["compression"] == 0:
                raw = comp_bytes
            else:
                raise RuntimeError(f"Unsupported compression method {e['compression']} in {fn}")

            crc = zlib.crc32(raw) & 0xFFFFFFFF
            crc_ok = (crc == e["crc32"]) and (len(raw) == e["uncompressed_size"])
            if not crc_ok:
                raise RuntimeError(
                    f"CRC/size mismatch for {fn}: got crc={crc:#x} len={len(raw)}, "
                    f"expected crc={e['crc32']:#x} len={e['uncompressed_size']}"
                )

            with open(out_file, "wb") as f:
                f.write(raw)
            summary.append((arch_stem, fn, out_file, len(raw), crc_ok))
            print(f"[OK CRC32] {arch_stem}: {fn} ({len(raw)/1e6:.2f} MB)")

    return summary


def audit_curve_tables(summary):
    csv.field_size_limit(10_000_000)
    audit_records = []
    for arch_stem, fn, out_file, sz, crc_ok in summary:
        low = os.path.basename(fn).lower()
        if not (low.startswith("curves") and low.endswith(".txt")):
            continue
        with open(out_file, "r", encoding="utf-8", errors="replace") as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader, [])
            col_idx = {c: i for i, c in enumerate(header)}
            exp_col = col_idx.get("Experiment")
            n_rows = 0
            exps = {}
            null_counts = {c: 0 for c in header[:35]}
            sample_row = None
            for row in reader:
                n_rows += 1
                if sample_row is None:
                    sample_row = row
                if exp_col is not None and exp_col < len(row):
                    ex = row[exp_col]
                    exps[ex] = exps.get(ex, 0) + 1
                for c in list(null_counts.keys()):
                    idx = col_idx[c]
                    val = row[idx].strip() if idx < len(row) else ""
                    if val in ("", "NaN", "nan", "NA", "null", "None"):
                        null_counts[c] += 1

        rec = {
            "archive": arch_stem,
            "file": fn,
            "size_mb": round(sz / 1e6, 2),
            "n_rows": n_rows,
            "n_cols": len(header),
            "columns": header,
            "experiments": exps,
            "null_counts_first35": {k: v for k, v in null_counts.items() if v > 0},
            "sample_row_preview": {header[i]: sample_row[i][:60] for i in range(min(len(header), 35))} if sample_row else {},
        }
        audit_records.append(rec)
        print(f"\n--- TABLE: {arch_stem} / {fn} ---")
        print(f"  Rows: {n_rows:,} | Cols: {len(header)} | Experiments ({len(exps)}): {exps}")
        print(f"  Columns: {header}")

    os.makedirs("analysis/step2a_decryptm/results", exist_ok=True)
    with open("analysis/step2a_decryptm/results/schema_audit.json", "w") as f:
        json.dump(audit_records, f, indent=2)

    akt_path = "data/decryptm/pride_akt_search.json"
    if os.path.exists(akt_path):
        with open(akt_path) as f:
            akt = json.load(f)
        print("\n=== PRIDE AKT INHIBITOR SEARCH ===")
        for q, items in akt.items():
            print(f"  Query '{q}': {len(items)} hits")
            for it in items[:8]:
                print(f"    - {it.get('accession')}: {it.get('title')} ({it.get('submissionDate')})")


if __name__ == "__main__":
    s = unpack_all()
    audit_curve_tables(s)
