#!/usr/bin/env python3
"""
Lossless Pure-Python SVG -> Vector PDF 1.4 Compiler for Publication Figures 1-4.
Supports: CSS <style> classes, <rect> (with rx rounded corners), <line>, <circle>,
<polyline>, <polygon>, <text> & <tspan>, text-anchor (start/middle/end) using exact
Adobe Helvetica / Helvetica-Bold AFM character widths, fill-opacity / opacity via PDF
ExtGState, stroke-dasharray, stroke-linecap/linejoin, transform="rotate(deg cx cy)",
WinAnsiEncoding, and Symbol font switching for arrows (↑, ↓).
"""

import math
import os
import re
import xml.etree.ElementTree as ET
import zlib

# Exact Adobe AFM widths (1/1000 em) for Helvetica and Helvetica-Bold
HELV_W = {
    ' ': 278, '!': 278, '"': 355, '#': 556, '$': 556, '%': 889, '&': 667, "'": 191,
    '(': 333, ')': 333, '*': 389, '+': 584, ',': 278, '-': 333, '.': 278, '/': 278,
    '0': 556, '1': 556, '2': 556, '3': 556, '4': 556, '5': 556, '6': 556, '7': 556,
    '8': 556, '9': 556, ':': 278, ';': 278, '<': 584, '=': 584, '>': 584, '?': 556,
    '@': 1015, 'A': 667, 'B': 667, 'C': 722, 'D': 722, 'E': 667, 'F': 611, 'G': 778,
    'H': 722, 'I': 278, 'J': 500, 'K': 667, 'L': 556, 'M': 833, 'N': 722, 'O': 778,
    'P': 667, 'Q': 778, 'R': 722, 'S': 667, 'T': 611, 'U': 722, 'V': 667, 'W': 944,
    'X': 667, 'Y': 667, 'Z': 611, '[': 278, '\\': 278, ']': 278, '^': 469, '_': 556,
    '`': 333, 'a': 556, 'b': 556, 'c': 500, 'd': 556, 'e': 556, 'f': 278, 'g': 556,
    'h': 556, 'i': 222, 'j': 222, 'k': 500, 'l': 222, 'm': 833, 'n': 556, 'o': 556,
    'p': 556, 'q': 556, 'r': 333, 's': 500, 't': 278, 'u': 556, 'v': 500, 'w': 722,
    'x': 500, 'y': 500, 'z': 500, '{': 334, '|': 260, '}': 334, '~': 584,
    '•': 350, '²': 333, '↑': 603, '↓': 603,
}
HELV_BOLD_W = {
    ' ': 278, '!': 333, '"': 474, '#': 556, '$': 556, '%': 889, '&': 722, "'": 238,
    '(': 333, ')': 333, '*': 389, '+': 584, ',': 278, '-': 333, '.': 278, '/': 278,
    '0': 556, '1': 556, '2': 556, '3': 556, '4': 556, '5': 556, '6': 556, '7': 556,
    '8': 556, '9': 556, ':': 333, ';': 333, '<': 584, '=': 584, '>': 584, '?': 611,
    '@': 975, 'A': 722, 'B': 722, 'C': 722, 'D': 722, 'E': 667, 'F': 611, 'G': 778,
    'H': 722, 'I': 278, 'J': 556, 'K': 722, 'L': 611, 'M': 833, 'N': 722, 'O': 778,
    'P': 667, 'Q': 778, 'R': 722, 'S': 667, 'T': 611, 'U': 722, 'V': 667, 'W': 944,
    'X': 667, 'Y': 667, 'Z': 611, '[': 333, '\\': 278, ']': 333, '^': 584, '_': 556,
    '`': 333, 'a': 556, 'b': 611, 'c': 556, 'd': 611, 'e': 556, 'f': 333, 'g': 611,
    'h': 611, 'i': 278, 'j': 278, 'k': 556, 'l': 278, 'm': 889, 'n': 611, 'o': 611,
    'p': 611, 'q': 611, 'r': 389, 's': 556, 't': 333, 'u': 611, 'v': 556, 'w': 778,
    'x': 556, 'y': 556, 'z': 500, '{': 389, '|': 280, '}': 389, '~': 584,
    '•': 350, '²': 333, '↑': 603, '↓': 603,
}

NAMED_COLORS = {
    "white": (1.0, 1.0, 1.0),
    "black": (0.0, 0.0, 0.0),
    "red": (1.0, 0.0, 0.0),
    "blue": (0.0, 0.0, 1.0),
    "green": (0.0, 0.5, 0.0),
    "gray": (0.5, 0.5, 0.5),
    "grey": (0.5, 0.5, 0.5),
}


def parse_color(val):
    if not val or val == "none" or val == "transparent":
        return None
    val = val.strip().lower()
    if val in NAMED_COLORS:
        return NAMED_COLORS[val]
    if val.startswith("#"):
        h = val[1:]
        if len(h) == 3:
            h = "".join(c * 2 for c in h)
        return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)
    m = re.match(r"rgb\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)", val)
    if m:
        return (int(m.group(1)) / 255.0, int(m.group(2)) / 255.0, int(m.group(3)) / 255.0)
    return (0.0, 0.0, 0.0)


def parse_num(val, default=0.0):
    if val is None:
        return default
    s = str(val).strip().replace("px", "").replace("pt", "")
    try:
        return float(s)
    except ValueError:
        return default


def is_bold_weight(w):
    if not w:
        return False
    w = str(w).strip().lower()
    if w in ("bold", "bolder"):
        return True
    try:
        return int(w) >= 600
    except ValueError:
        return False


def text_width_pts(text, font_size, bold=False):
    tbl = HELV_BOLD_W if bold else HELV_W
    return sum(tbl.get(ch, 556) for ch in text) * font_size / 1000.0


def pdf_escape_bytes(b_data):
    out = bytearray()
    out.append(ord("("))
    for b in b_data:
        if b in (ord("("), ord(")"), ord("\\")):
            out.append(ord("\\"))
            out.append(b)
        elif b < 32 or b > 126:
            out.extend(f"\\{b:03o}".encode("ascii"))
        else:
            out.append(b)
    out.append(ord(")"))
    return out.decode("ascii")


def encode_runs(text, bold):
    """Splits text into runs of (font_key, encoded_bytes) handling Symbol arrows ↑/↓."""
    base_font = "/F2" if bold else "/F1"
    runs = []
    cur_f = None
    cur_b = bytearray()
    for ch in text:
        if ch == "↑":
            f, b = "/F3", 0xAD
        elif ch == "↓":
            f, b = "/F3", 0xAF
        elif ch == "•":
            f, b = base_font, 0x95
        elif ch == "²":
            f, b = base_font, 0xB2
        else:
            f = base_font
            b = ch.encode("cp1252", errors="replace")[0]
        if f != cur_f:
            if cur_b:
                runs.append((cur_f, bytes(cur_b)))
            cur_f = f
            cur_b = bytearray([b])
        else:
            cur_b.append(b)
    if cur_b:
        runs.append((cur_f, bytes(cur_b)))
    return runs


def parse_css(root):
    classes = {}
    for st in root.iter():
        if st.tag.split("}")[-1] == "style" and st.text:
            for m in re.finditer(r"\.([a-zA-Z0-9_-]+)\s*\{([^}]+)\}", st.text):
                cname = m.group(1)
                props = {}
                for decl in m.group(2).split(";"):
                    if ":" in decl:
                        k, v = decl.split(":", 1)
                        props[k.strip()] = v.strip()
                classes[cname] = props
    return classes


def convert_svg_to_pdf(svg_path, pdf_path, top_crop=0.0):
    tree = ET.parse(svg_path)
    root = tree.getroot()
    css = parse_css(root)

    vb = root.attrib.get("viewBox")
    if vb:
        _, _, W, H = [float(x) for x in vb.replace(",", " ").split()]
    else:
        W = parse_num(root.attrib.get("width"), 1200.0)
        H = parse_num(root.attrib.get("height"), 900.0)

    gs_map = {}  # (fill_alpha_int, stroke_alpha_int) -> "/GS1"

    def get_gs(fa, sa):
        key = (round(fa, 3), round(sa, 3))
        if key not in gs_map:
            gs_map[key] = f"GS{len(gs_map) + 1}"
        return gs_map[key]

    cmds = []
    # White canvas background safety
    cmds.append(f"1 1 1 rg 0 0 {W:.2f} {H:.2f} re f")

    def resolve_style(el, inherited=None):
        st = dict(inherited or {})
        cls_attr = el.attrib.get("class", "")
        for cname in cls_attr.split():
            if cname in css:
                st.update(css[cname])
        if "style" in el.attrib:
            for decl in el.attrib["style"].split(";"):
                if ":" in decl:
                    k, v = decl.split(":", 1)
                    st[k.strip()] = v.strip()
        for k, v in el.attrib.items():
            if k not in ("class", "style"):
                st[k] = v
        return st

    KAPPA = 0.5522847498

    def rounded_rect_path(x, y_svg, w, h, rx):
        # Convert SVG (x, y_svg top-down) to PDF bottom-up (x, y_bot)
        yb = H - y_svg - h
        yt = H - y_svg
        if rx <= 0.05:
            return f"{x:.3f} {yb:.3f} {w:.3f} {h:.3f} re"
        r = min(rx, w / 2.0, h / 2.0)
        c = r * KAPPA
        parts = [
            f"{x + r:.3f} {yb:.3f} m",
            f"{x + w - r:.3f} {yb:.3f} l",
            f"{x + w - r + c:.3f} {yb:.3f} {x + w:.3f} {yb + r - c:.3f} {x + w:.3f} {yb + r:.3f} c",
            f"{x + w:.3f} {yt - r:.3f} l",
            f"{x + w:.3f} {yt - r + c:.3f} {x + w - r + c:.3f} {yt:.3f} {x + w - r:.3f} {yt:.3f} c",
            f"{x + r:.3f} {yt:.3f} l",
            f"{x + r - c:.3f} {yt:.3f} {x:.3f} {yt - r + c:.3f} {x:.3f} {yt - r:.3f} c",
            f"{x:.3f} {yb + r:.3f} l",
            f"{x:.3f} {yb + r - c:.3f} {x + r - c:.3f} {yb:.3f} {x + r:.3f} {yb:.3f} c",
            "h",
        ]
        return " ".join(parts)

    def circle_path(cx, cy_svg, r):
        cy = H - cy_svg
        c = r * KAPPA
        return " ".join([
            f"{cx + r:.3f} {cy:.3f} m",
            f"{cx + r:.3f} {cy + c:.3f} {cx + c:.3f} {cy + r:.3f} {cx:.3f} {cy + r:.3f} c",
            f"{cx - c:.3f} {cy + r:.3f} {cx - r:.3f} {cy + c:.3f} {cx - r:.3f} {cy:.3f} c",
            f"{cx - r:.3f} {cy - c:.3f} {cx - c:.3f} {cy - r:.3f} {cx:.3f} {cy - r:.3f} c",
            f"{cx + c:.3f} {cy - r:.3f} {cx + r:.3f} {cy - c:.3f} {cx + r:.3f} {cy:.3f} c",
            "h",
        ])

    def apply_paint_prefix(st, default_fill="#000000"):
        op = parse_num(st.get("opacity"), 1.0)
        fa = op * parse_num(st.get("fill-opacity"), 1.0)
        sa = op * parse_num(st.get("stroke-opacity"), 1.0)
        gs_name = get_gs(fa, sa)
        out = [f"/{gs_name} gs"]

        fill_raw = st.get("fill", default_fill)
        fcol = parse_color(fill_raw)
        scol = parse_color(st.get("stroke", "none"))
        if fcol is not None:
            out.append(f"{fcol[0]:.4f} {fcol[1]:.4f} {fcol[2]:.4f} rg")
        if scol is not None:
            out.append(f"{scol[0]:.4f} {scol[1]:.4f} {scol[2]:.4f} RG")
            sw = parse_num(st.get("stroke-width"), 1.0)
            out.append(f"{sw:.3f} w")
            da = st.get("stroke-dasharray", "none")
            if da and da != "none":
                nums = [float(x) for x in re.findall(r"[0-9.]+", da)]
                out.append(f"[{' '.join(f'{n:.2f}' for n in nums)}] 0 d")
            else:
                out.append("[] 0 d")
            lc = st.get("stroke-linecap", "butt")
            out.append({"butt": "0 J", "round": "1 J", "square": "2 J"}.get(lc, "0 J"))
            lj = st.get("stroke-linejoin", "miter")
            out.append({"miter": "0 j", "round": "1 j", "bevel": "2 j"}.get(lj, "0 j"))
        return out, fcol is not None, scol is not None

    def paint_op(has_fill, has_stroke):
        if has_fill and has_stroke:
            return "B"
        if has_fill:
            return "f"
        if has_stroke:
            return "S"
        return "n"

    def apply_transform(st):
        tf = st.get("transform", "")
        if not tf:
            return None
        m = re.search(r"rotate\(\s*([+-]?[0-9.]+)(?:[\s,]+([+-]?[0-9.]+)[\s,]+([+-]?[0-9.]+))?\s*\)", tf)
        if m:
            ang_svg = float(m.group(1))
            cx = float(m.group(2) or 0.0)
            cy_svg = float(m.group(3) or 0.0)
            cy = H - cy_svg
            # SVG clockwise angle a in y-down == PDF counterclockwise angle -a in y-up!
            theta = math.radians(-ang_svg)
            ca, sa = math.cos(theta), math.sin(theta)
            tx = cx - cx * ca + cy * sa
            ty = cy - cx * sa - cy * ca
            return f"{ca:.6f} {sa:.6f} {-sa:.6f} {ca:.6f} {tx:.3f} {ty:.3f} cm"
        return None

    def walk(el, inherited):
        tag = el.tag.split("}")[-1]
        if tag in ("defs", "style"):
            return
        st = resolve_style(el, inherited)

        if tag in ("svg", "g"):
            for child in el:
                walk(child, st)
            return

        cmds.append("q")
        t_cm = apply_transform(st)
        if t_cm:
            cmds.append(t_cm)

        if tag == "rect":
            w = parse_num(st.get("width"))
            h = parse_num(st.get("height"))
            if w > 0 and h > 0:
                p_pre, hf, hs = apply_paint_prefix(st, default_fill="#000000")
                cmds.extend(p_pre)
                cmds.append(rounded_rect_path(
                    parse_num(st.get("x")),
                    parse_num(st.get("y")),
                    w, h,
                    parse_num(st.get("rx"), 0.0),
                ))
                cmds.append(paint_op(hf, hs))

        elif tag == "circle":
            r = parse_num(st.get("r"))
            if r > 0:
                p_pre, hf, hs = apply_paint_prefix(st, default_fill="#000000")
                cmds.extend(p_pre)
                cmds.append(circle_path(parse_num(st.get("cx")), parse_num(st.get("cy")), r))
                cmds.append(paint_op(hf, hs))

        elif tag == "line":
            p_pre, _, hs = apply_paint_prefix(st, default_fill="none")
            if hs:
                cmds.extend(p_pre)
                x1, y1 = parse_num(st.get("x1")), H - parse_num(st.get("y1"))
                x2, y2 = parse_num(st.get("x2")), H - parse_num(st.get("y2"))
                cmds.append(f"{x1:.3f} {y1:.3f} m {x2:.3f} {y2:.3f} l S")

        elif tag in ("polyline", "polygon"):
            pts_raw = re.findall(r"[+-]?[0-9.]+", st.get("points", ""))
            if len(pts_raw) >= 4:
                p_pre, hf, hs = apply_paint_prefix(st, default_fill="none" if tag == "polyline" else "#000000")
                cmds.extend(p_pre)
                pts = [(float(pts_raw[i]), H - float(pts_raw[i + 1])) for i in range(0, len(pts_raw) - 1, 2)]
                seg = [f"{pts[0][0]:.3f} {pts[0][1]:.3f} m"]
                for px, py in pts[1:]:
                    seg.append(f"{px:.3f} {py:.3f} l")
                if tag == "polygon":
                    seg.append("h")
                cmds.append(" ".join(seg))
                cmds.append(paint_op(hf, hs))

        elif tag == "text":
            # Collect segments (el.text + <tspan> children + tails)
            segs = []
            if el.text:
                segs.append((el.text, st))
            for ch_el in el:
                if ch_el.tag.split("}")[-1] == "tspan":
                    cst = resolve_style(ch_el, st)
                    if ch_el.text:
                        segs.append((ch_el.text, cst))
                    if ch_el.tail:
                        segs.append((ch_el.tail, st))
            if segs:
                x0 = parse_num(st.get("x"))
                y0 = H - parse_num(st.get("y"))
                anchor = st.get("text-anchor", "start").strip()
                total_w = sum(
                    text_width_pts(txt_s, parse_num(s_st.get("font-size"), 11.0), is_bold_weight(s_st.get("font-weight")))
                    for txt_s, s_st in segs
                )
                if anchor == "middle":
                    cur_x = x0 - total_w / 2.0
                elif anchor == "end":
                    cur_x = x0 - total_w
                else:
                    cur_x = x0

                for txt_s, s_st in segs:
                    fs = parse_num(s_st.get("font-size"), 11.0)
                    bold = is_bold_weight(s_st.get("font-weight"))
                    fcol = parse_color(s_st.get("fill", "#0f172a")) or (0.0, 0.0, 0.0)
                    op = parse_num(s_st.get("opacity"), 1.0) * parse_num(s_st.get("fill-opacity"), 1.0)
                    gs_name = get_gs(op, 1.0)
                    dy = -parse_num(s_st.get("dy"), 0.0)
                    dx = parse_num(s_st.get("dx"), 0.0)
                    cur_x += dx
                    for fkey, b_run in encode_runs(txt_s, bold):
                        # Compute exact advance of this run
                        cmds.append(
                            f"/{gs_name} gs {fcol[0]:.4f} {fcol[1]:.4f} {fcol[2]:.4f} rg "
                            f"BT {fkey} {fs:.2f} Tf 1 0 0 1 {cur_x:.3f} {y0 + dy:.3f} Tm {pdf_escape_bytes(b_run)} Tj ET"
                        )
                        # Advance cur_x
                        tbl = HELV_BOLD_W if bold else HELV_W
                        for b_byte in b_run:
                            if fkey == "/F3":
                                cur_x += 603 * fs / 1000.0
                            else:
                                ch_dec = bytes([b_byte]).decode("cp1252", errors="replace")
                                cur_x += tbl.get(ch_dec, 556) * fs / 1000.0

        cmds.append("Q")

    walk(root, {})

    y_top_box = H - top_crop
    if top_crop > 0:
        cmds.append(f"1 1 1 rg 0 {y_top_box:.2f} {W:.2f} {top_crop + 5:.2f} re f")

    stream_bytes = zlib.compress("\n".join(cmds).encode("ascii"))

    # Assemble valid PDF 1.4 file
    objs = []

    def add_obj(body_bytes):
        objs.append(body_bytes)
        return len(objs)

    f1_id = add_obj(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>")
    f2_id = add_obj(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>")
    f3_id = add_obj(b"<< /Type /Font /Subtype /Type1 /BaseFont /Symbol >>")

    gs_entries = []
    for (fa, sa), gname in gs_map.items():
        gid = add_obj(f"<< /Type /ExtGState /ca {fa:.3f} /CA {sa:.3f} >>".encode("ascii"))
        gs_entries.append(f"/{gname} {gid} 0 R")

    contents_id = add_obj(
        f"<< /Length {len(stream_bytes)} /Filter /FlateDecode >>\nstream\n".encode("ascii")
        + stream_bytes
        + b"\nendstream"
    )

    res_dict = (
        f"<< /Font << /F1 {f1_id} 0 R /F2 {f2_id} 0 R /F3 {f3_id} 0 R >> "
        f"/ExtGState << {' '.join(gs_entries)} >> >>"
    )
    page_id = add_obj(
        f"<< /Type /Page /Parent {{PAGES_ID}} 0 R /MediaBox [0 0 {W:.2f} {y_top_box:.2f}] "
        f"/CropBox [0 0 {W:.2f} {y_top_box:.2f}] "
        f"/Resources {res_dict} /Contents {contents_id} 0 R >>".encode("ascii")
    )
    pages_id = add_obj(f"<< /Type /Pages /Kids [{page_id} 0 R] /Count 1 >>".encode("ascii"))
    objs[page_id - 1] = objs[page_id - 1].replace(b"{PAGES_ID}", str(pages_id).encode("ascii"))
    cat_id = add_obj(f"<< /Type /Catalog /Pages {pages_id} 0 R >>".encode("ascii"))

    out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets = []
    for idx, ob in enumerate(objs, start=1):
        offsets.append(len(out))
        out.extend(f"{idx} 0 obj\n".encode("ascii"))
        out.extend(ob)
        out.extend(b"\nendobj\n")

    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer\n<< /Size {len(objs) + 1} /Root {cat_id} 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )

    with open(pdf_path, "wb") as f:
        f.write(out)
    print(f"Compiled {os.path.basename(svg_path)} -> {os.path.basename(pdf_path)} ({len(out):,} bytes)")


if __name__ == "__main__":
    fig_dir = os.path.dirname(os.path.abspath(__file__))
    pairs = [
        ("Figure1_Theorems_Overview.svg", "Figure1_Theorems_Overview.pdf", 68.0),
        ("Figure2_decryptM_Validation.svg", "Figure2_decryptM_Validation.pdf", 56.0),
        ("Figure3_PROTAC_Inhibitor_Discordance.svg", "Figure3_PROTAC_Inhibitor_Discordance.pdf", 55.0),
        ("Figure4_PanCancer_DepMap_Validation.svg", "Figure4_PanCancer_DepMap_Validation.pdf", 53.0),
    ]
    for s, p, tc in pairs:
        convert_svg_to_pdf(os.path.join(fig_dir, s), os.path.join(fig_dir, p), top_crop=tc)
