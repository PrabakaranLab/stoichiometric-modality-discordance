#!/usr/bin/env python3
"""
Targeted fetcher for PXD021836 (Wiechmann et al., Kuster Lab, ACS Chem. Biol. 2021):
'Chemical phosphoproteomics sheds new light on the targets and modes of action of AKT inhibitors'
Comparing ATP-competitive (Ipatasertib/GDC-0068, Capivasertib/AZD5363, GSK690693, Afuresertib)
vs. allosteric (MK-2206, BAY1125976, ARQ092/Miransertib, Borussertib) AKT inhibitors.
"""
import json
import os
import re
import struct
import urllib.request

OUT_DIR = "data/pxd021836_akt"
os.makedirs(OUT_DIR, exist_ok=True)


def http_get(url: str, headers=None, timeout: int = 180):
    hdrs = {"User-Agent": "Python-urllib/3"}
    if headers:
        hdrs.update(headers)
    last_err = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read(), dict(resp.headers)
        except Exception as err:
            last_err = err
            print(f"  [WARN] attempt {attempt+1}/3 failed for {url}: {err}", flush=True)
    raise last_err


def ftp_to_https(loc: str) -> str:
    if loc.startswith("ftp://ftp.pride.ebi.ac.uk/"):
        return "https://ftp.pride.ebi.ac.uk/" + loc[len("ftp://ftp.pride.ebi.ac.uk/"):]
    return loc


def inspect_and_slice_zip(url: str, fname: str, total_size: int):
    stem = fname[:-4]
    zdir = os.path.join(OUT_DIR, stem)
    os.makedirs(zdir, exist_ok=True)
    tail_len = min(total_size, 524288)
    tail_buf, _ = http_get(url, {"Range": f"bytes=-{tail_len}"})
    eocd = tail_buf.rfind(b"PK\x05\x06")
    if eocd < 0:
        print(f"  [SKIP] No EOCD in {fname}", flush=True)
        return
    (_, _, _, _, cd_size, cd_offset, _) = struct.unpack("<HHHHIIH", tail_buf[eocd + 4 : eocd + 22])
    tail_start = total_size - len(tail_buf)
    if cd_offset < tail_start:
        cd_buf, _ = http_get(url, {"Range": f"bytes={cd_offset}-{total_size - 1}"})
        tail_buf = cd_buf
        tail_start = cd_offset

    pos = cd_offset - tail_start
    end = pos + cd_size
    entries = []
    while pos < end and tail_buf[pos : pos + 4] == b"PK\x01\x02":
        (
            ver_made, ver_need, flags, comp, mod_t, mod_d, crc, csize, usize,
            fn_len, ex_len, cm_len, disk_st, iattr, eattr, lhoff
        ) = struct.unpack("<HHHHHHIIIHHHHHII", tail_buf[pos + 4 : pos + 46])
        entry_fn = tail_buf[pos + 46 : pos + 46 + fn_len].decode("utf-8", errors="replace")
        entries.append({
            "filename": entry_fn,
            "compression": comp,
            "crc32": crc,
            "compressed_size": csize,
            "uncompressed_size": usize,
            "local_header_offset": lhoff,
        })
        pos += 46 + fn_len + ex_len + cm_len

    with open(os.path.join(zdir, "manifest.json"), "w") as f:
        json.dump({"archive": fname, "url": url, "total_size": total_size, "entries": entries}, f, indent=2)

    for e in entries:
        efn = e["filename"]
        low = efn.lower()
        print(f"    ZIP entry: {efn} ({e['compressed_size']/1e6:.2f} -> {e['uncompressed_size']/1e6:.2f} MB)", flush=True)
        # Fetch compact summary/phospho site tables (Phospho (STY)Sites.txt, curves, xlsx, csv, summary), skip msms/evidence > 150MB or pdfs
        if e["uncompressed_size"] == 0 or low.endswith((".pdf", ".raw", ".mqpar.xml")):
            continue
        base = os.path.basename(low)
        is_wanted = (
            "phospho" in base
            or "curve" in base
            or "summary" in base
            or "protein" in base
            or "kinobead" in base
            or low.endswith((".xlsx", ".csv", ".tsv", ".toml"))
            or (low.endswith(".txt") and e["compressed_size"] <= 60_000_000 and base not in ("msms.txt", "msmsscans.txt", "mzrange.txt", "allpeptides.txt", "peptides.txt", "evidence.txt"))
        )
        if not is_wanted:
            continue
        safe = efn.replace("/", "__")
        out_bin = os.path.join(zdir, safe + ".deflate")
        if os.path.exists(out_bin) and os.path.getsize(out_bin) >= e["compressed_size"] + 30:
            continue
        end_b = min(total_size - 1, e["local_header_offset"] + e["compressed_size"] + 512 + len(efn.encode("utf-8")))
        print(f"    [GET SLICE] {efn} ({e['compressed_size']/1e6:.2f} MB)...", flush=True)
        raw_s, _ = http_get(url, {"Range": f"bytes={e['local_header_offset']}-{end_b}"}, timeout=300)
        with open(out_bin, "wb") as f:
            f.write(raw_s)


def main():
    api_url = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD021836/files?pageSize=200"
    raw_json, _ = http_get(api_url)
    files = json.loads(raw_json.decode("utf-8"))
    if isinstance(files, dict):
        files = files.get("_embedded", {}).get("files", files.get("list", []))
    with open(os.path.join(OUT_DIR, "pride_files.json"), "w") as f:
        json.dump(files, f, indent=2)

    print(f"PXD021836 file count (first page): {len(files)}", flush=True)
    non_raw = [it for it in files if not it.get("fileName", "").lower().endswith(".raw")]
    for it in non_raw:
        fn = it.get("fileName", "")
        sz = it.get("fileSizeBytes", 0)
        locs = [loc.get("value", "") for loc in it.get("publicFileLocations", []) if loc.get("value", "").startswith(("ftp://", "http"))]
        if not locs:
            continue
        url = ftp_to_https(locs[0])
        print(f"  Non-RAW: {fn} ({sz/1e6:.2f} MB) -> {url}", flush=True)
        if fn.lower().endswith(".zip"):
            if sz <= 4_000_000_000:
                inspect_and_slice_zip(url, fn, sz)
        elif fn.lower().endswith((".txt", ".tsv", ".csv", ".xlsx")) and sz <= 120_000_000:
            out_p = os.path.join(OUT_DIR, fn)
            if not os.path.exists(out_p):
                print(f"  [GET FILE] {fn} ({sz/1e6:.2f} MB)...", flush=True)
                data, _ = http_get(url, timeout=300)
                with open(out_p, "wb") as f:
                    f.write(data)

    # Also check FTP directory listing in case pagination > 200 hid processed files
    if files:
        locs0 = [loc.get("value", "") for loc in files[0].get("publicFileLocations", []) if "ftp.pride.ebi.ac.uk" in loc.get("value", "")]
        if locs0:
            dir_url = ftp_to_https(locs0[0]).rsplit("/", 1)[0] + "/"
            print(f"\nChecking directory listing: {dir_url}", flush=True)
            html_bytes, _ = http_get(dir_url)
            html = html_bytes.decode("utf-8", errors="replace")
            with open(os.path.join(OUT_DIR, "pride_dir.html"), "w") as f:
                f.write(html)
            seen_names = {it.get("fileName", "") for it in non_raw}
            for line in html.splitlines():
                m = re.search(r'href="([^"]+)"', line)
                if not m:
                    continue
                hfn = m.group(1)
                if hfn in seen_names or hfn.startswith("?") or hfn == "../" or hfn.lower().endswith((".raw", ".fasta")):
                    continue
                furl = dir_url + hfn
                print(f"  Extra non-RAW from dir: {hfn}", flush=True)
                if hfn.lower().endswith(".zip"):
                    # Get size via HEAD / 1-byte Range
                    _, hdrs = http_get(furl, {"Range": "bytes=0-0"})
                    cr = hdrs.get("Content-Range", "")
                    msz = re.search(r"/(\d+)$", cr)
                    if msz and int(msz.group(1)) <= 4_000_000_000:
                        inspect_and_slice_zip(furl, hfn, int(msz.group(1)))
                elif hfn.lower().endswith((".txt", ".tsv", ".csv", ".xlsx")):
                    out_p = os.path.join(OUT_DIR, hfn)
                    if not os.path.exists(out_p):
                        data, _ = http_get(furl, timeout=300)
                        with open(out_p, "wb") as f:
                            f.write(data)

    print("\nFinished PXD021836 targeted AKT inhibitor download.", flush=True)


if __name__ == "__main__":
    main()
