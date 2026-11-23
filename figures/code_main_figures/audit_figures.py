#!/usr/bin/env python3
"""Check the figures the way the reader sees them, not the way the scripts meant them.

Every defect found by hand so far was invisible to the check I was running:

  * the manifest pointed panel 1k at a file no script writes, so a colour fix lived
    in the script and never reached the page -> ORPHAN / STALE
  * Unicode superscripts and minus signs rendered in R and dropped out of the PDF
    reader -> GLYPH
  * seven panels shipped with my own revision notes printed under them -> CAPTION
  * a pale green that encoded nothing, and a hue that already meant a cell type,
    appeared in panels nobody had re-examined -> HUE

So this reads the built PDFs and PNGs under panels_by_figure/, which is what the
assembler and the decks are made from, and reports per panel. It proves nothing
about whether a panel's numbers are right; it catches the four classes above.
"""
import json
import os
import re
import subprocess
import sys
from collections import Counter

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE = os.path.join(PROJ, "code_main_figures")
PANELS = os.path.join(PROJ, "panels_by_figure")

# the figure's declared palette: the six cell-type keys, the two group colours, and
# the two sequential ramps. A hue outside this set is either new or a mistake.
DECLARED = {
    # the six cell-type keys, read off panel a (counts matched to the cell numbers)
    "#C1666B": "Fibroblast / HMS red", "#6A8EAE": "Endothelial",
    "#7FB069": "Hepatocyte", "#E3A857": "Myeloid", "#8E7CC3": "T/NK",
    "#5BC0BE": "B",
    # the two group colours in g, l and m. Adjacent-normal is the reference and is
    # neutral grey; HCC carries the mechanical red. The periwinkle #6F83E8 and
    # salmon #F06B6D they replaced are gone from the figure.
    "#AFB5BD": "adjacent-normal", "#68707A": "adjacent-normal dark",
    "#C94F53": "HCC / mechanical score", "#9B2F33": "HCC dark",
    # the trait-relevance ramp shared by e and h
    "#AFB8E0": "TRS mid", "#5059A0": "TRS deep", "#2A2E63": "TRS dark",
    "#4E86B5": "density blue",
    # the docked pose in Figure 8f and Supplementary Fig. 7g,h. The receptor is
    # neutral grey, so the pose is the only saturated thing in those panels.
    "#E8369E": "docked pose", "#62C6DE": "receptor cartoon",
    "#2E93AD": "contact residues",
    # Figure 5k's time horizons: three hues that leave red to the risk groups
    "#E03025": "1-year ROC", "#2A33CC": "3-year ROC", "#8C8C8C": "5-year ROC",
}
ASCII_OK = set(" \t\n\r")


def pdf_text(path):
    try:
        import pymupdf
    except ImportError:
        return None
    try:
        with pymupdf.open(path) as d:
            return "\n".join(p.get_text() for p in d)
    except Exception:
        return None


# Not every non-ASCII character is a problem: a minus sign or a Greek rho that
# extracts correctly also has a working glyph->unicode map and renders fine. The
# failure the reader actually showed was a superscript collapsing to a base digit,
# so those codepoints, and any character that extracts as U+FFFD, are the targets.
SUPERS = set("\u00b2\u00b3\u00b9\u00bc\u00bd\u00be")
SUPERS |= {chr(c) for c in range(0x2070, 0x209d)}


def glyph_hits(txt):
    """Superscript or unmappable characters, the ones that misrender in a reader."""
    return Counter(c for c in txt if c in SUPERS or c == "\ufffd")


def caption_hits(path):
    """A long low line of prose is a caption, which belongs in the legend."""
    try:
        import pymupdf
    except ImportError:
        return []
    out = []
    with pymupdf.open(path) as d:
        for page in d:
            h = page.rect.height
            for b in page.get_text("blocks"):
                x0, y0, x1, y1, text = b[:5]
                text = " ".join(text.split())
                # bottom fifth of the panel, a full sentence's worth of words
                # a repeated axis label across facets is not a sentence
                toks = text.split()
                words = sorted({w for w in toks if len(w) > 2 and w[0].isalpha()})
                nums = [w for w in text.split() if re.match(r"^[-\u2212]?[\d.]+$", w)]
                # an axis is numbers with a short title; a caption is prose
                if (y0 > h * 0.80 and len(words) >= 9
                        and len(nums) <= len(text.split()) * 0.3):
                    out.append(text[:110])
    return out


def hue_hits(png):
    """Saturated colours covering real area that the figure never declared."""
    try:
        from PIL import Image
    except ImportError:
        return []
    im = Image.open(png).convert("RGB")
    im.thumbnail((400, 400))
    n = im.width * im.height
    seen = Counter()
    for cnt, (r, g, b) in im.getcolors(maxcolors=1 << 24) or []:
        mx, mn = max(r, g, b), min(r, g, b)
        if mx < 60 or mx - mn < 40:          # near-grey or near-black: not a hue
            continue
        seen[(r, g, b)] += cnt
    decl = [tuple(int(h[i:i + 2], 16) for i in (1, 3, 5)) for h in DECLARED]
    out = []
    for (r, g, b), cnt in seen.most_common():
        if cnt / n < 0.004:                  # under 0.4% of the panel: an anti-alias edge
            continue
        # distance to the nearest declared colour, allowing for alpha over white
        d = min(min(abs(r - dr) + abs(g - dg) + abs(b - db),
                    # the same hue lightened toward white by any alpha
                    abs((r - 255) * 255 // max(1, dr - 255) - 255) if dr < 250 else 999)
                for dr, dg, db in decl)
        near = min(decl, key=lambda c: abs(r - c[0]) + abs(g - c[1]) + abs(b - c[2]))
        # alpha-over-white check: is (r,g,b) on the segment from white to a declared hue?
        if on_white_ramp(r, g, b, decl):
            continue
        if d > 90:
            out.append("#%02X%02X%02X %.1f%% (nearest #%02X%02X%02X)"
                       % (r, g, b, 100 * cnt / n, *near))
    return out[:4]


def on_white_ramp(r, g, b, decl, tol=26):
    """True if this colour is a declared hue mixed toward white or toward black.

    Both ends of a sequential ramp are the declared hue: a dark red heatmap cell and
    a pale red one are the same encoding, so neither is a foreign colour.
    """
    for dr, dg, db in decl:
        for end in ((255, 255, 255), (0, 0, 0)):
            for a in range(0, 101, 5):
                f = a / 100
                if (abs(r - (end[0] + (dr - end[0]) * f)) < tol
                        and abs(g - (end[1] + (dg - end[1]) * f)) < tol
                        and abs(b - (end[2] + (db - end[2]) * f)) < tol):
                    return True
    return False


def writers():
    """{panel file stem: [scripts that write it]} by grepping the build scripts."""
    out = {}
    names = [f for f in os.listdir(CODE) if f.endswith((".R", ".py"))]
    blobs = {f: open(os.path.join(CODE, f), errors="replace").read() for f in names}
    for rec in json.load(open(os.path.join(PROJ, "panel_manifest.json"))):
        stem = os.path.splitext(os.path.basename(rec["file"]))[0]
        out[stem] = [f for f, t in blobs.items() if stem in t]
    return out


def main():
    man = json.load(open(os.path.join(PROJ, "panel_manifest.json")))
    wr = writers()
    newest_script = max(os.path.getmtime(os.path.join(CODE, f))
                        for f in os.listdir(CODE) if f.endswith((".R", ".py")))
    rows = []
    for rec in man:
        src = os.path.join(PROJ, rec["file"])
        stem = os.path.splitext(os.path.basename(rec["file"]))[0]
        tag = f"Fig{rec['fig']}{rec['letter']}"
        if not os.path.exists(src):
            rows.append((tag, "MISSING", rec["file"]))
            continue
        # "keep" and "promote" panels are existing files, not script output
        if rec["kind"] in ("new", "redraw") and not wr.get(stem):
            rows.append((tag, "ORPHAN", f"{stem}: no script writes this name"))
        built = os.path.join(PANELS, f"Figure{rec['fig']}", f"Figure{rec['fig']}_{rec['letter']}.pdf")
        if not os.path.exists(built):
            rows.append((tag, "NOT EXPORTED", built))
            continue
        txt = pdf_text(built) or ""
        bad = glyph_hits(txt)
        if bad:
            rows.append((tag, "GLYPH", ", ".join(f"{c!r}x{n}" for c, n in bad.most_common(6))))
        for cap in caption_hits(built):
            rows.append((tag, "CAPTION", cap))
        png = built[:-4] + ".png"
        if os.path.exists(png):
            for hit in hue_hits(png):
                rows.append((tag, "HUE", hit))
    for tag, kind, detail in rows:
        print(f"{tag:<8}{kind:<14}{detail}")
    print(f"\n{len(man)} manifest panels checked; {len(rows)} flags")
    print("classes: MISSING/ORPHAN (the file the figure uses is not the one a script "
          "writes), GLYPH (non-ASCII text, which a PDF reader may drop), CAPTION "
          "(explanatory prose inside the panel), HUE (a saturated colour the figure "
          "never declared).")
    return 1 if rows else 0


if __name__ == "__main__":
    sys.exit(main())
