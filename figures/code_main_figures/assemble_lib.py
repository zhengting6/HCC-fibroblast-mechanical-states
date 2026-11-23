#!/usr/bin/env python3
"""Shared geometry and renderers for composing figures from individual panels.

Transform order matters: svgutils' ``.scale()`` followed by ``.move()`` emits
   ``scale(s) translate(x, y)``, so the translation is applied in the scaled
   coordinate system and every panel lands at x*s instead of x. Everything piled
   up at the top left. Use a single ``moveto(x, y, scale_x=s)``, which emits
   ``translate(x, y) scale(s)``.

Embedded panel letters are removed before final labels are added. Each figure is
exported as SVG, PDF and PNG from the corresponding panel files.
"""
import base64
import json
import os
import re
import subprocess
from lxml import etree

MM = 3.7795275591          # px per mm at 96 dpi (the unit svgutils works in)
PT = 72.0 / 25.4           # pt per mm (the unit PDF works in)
SVG_NS = "http://www.w3.org/2000/svg"
NS = {"s": SVG_NS}



# PowerPoint turns an SVG into one shape per drawing primitive when you convert it
# to editable objects. A heat map or an oncoplot is tens of thousands of tiles, which
# makes the slide unusable, so panels above this many primitives are embedded as a
# 600 dpi raster instead. Nothing in those panels is edited by hand anyway.
VECTOR_LIMIT = 3000


def vector_count(svg_path):
    root = etree.parse(svg_path).getroot()
    tags = ("path", "polygon", "polyline", "circle", "rect", "line", "use")
    return sum(len(list(root.iter("{%s}%s" % (SVG_NS, t)))) for t in tags)


def _raster_panel(svg_path):
    """True when this panel should go in as an image rather than as a vector tree."""
    return vector_count(svg_path) > VECTOR_LIMIT


# ----------------------------------------------------------------- geometry --
def _svg_size_mm(path):
    root = etree.parse(path).getroot()

    def num(v):
        if v is None:
            return None
        v = v.strip()
        for unit, k in (("mm", 1.0), ("pt", 25.4 / 72), ("px", 25.4 / 96), ("in", 25.4)):
            if v.endswith(unit):
                return float(v[: -len(unit)]) * k
        return float(v) * 25.4 / 96          # unitless means px

    w, h = num(root.get("width")), num(root.get("height"))
    if w is None or h is None:                # fall back to the viewBox
        vb = [float(x) for x in root.get("viewBox").split()]
        w, h = vb[2] * 25.4 / 96, vb[3] * 25.4 / 96
    return w, h


def layout(rows, panel_path, width_mm=180.0, gap_mm=2.5, label_mm=4.0,
           max_row_mm=58.0):
    """Return [(letter, path, x_mm, y_mm, scale)], total height.

    Panels in a row are first brought to a common height, then the row is scaled
    so it spans the full figure width.
    """
    placed, y = [], 0.0
    for row in rows:
        sizes = [(L, panel_path(L)) for L in row]
        dims = [(L, p) + _svg_size_mm(p) for L, p in sizes]
        h_ref = min(h for *_, h in dims)
        widths = [w * (h_ref / h) for *_, w, h in dims]
        k = (width_mm - gap_mm * (len(widths) - 1)) / sum(widths)
        # a row with only one or two short panels would otherwise be stretched to the
        # full page width and tower over the rest of the figure; cap its height and
        # let it sit left-aligned instead
        if h_ref * k > max_row_mm:
            k = max_row_mm / h_ref
        x = 0.0
        for (L, p, w, h), wid in zip(dims, widths):
            placed.append((L, p, x, y + label_mm, (wid * k) / w))
            x += wid * k + gap_mm
        y += h_ref * k + label_mm + gap_mm
    return placed, y - gap_mm


# ------------------------------------------------------------ letter removal --
def _text_size(el):
    size = el.get("font-size") or ""
    style = el.get("style") or ""
    if "font-size" in style and not size:
        size = style.split("font-size:")[1].split(";")[0]
    try:
        return float(str(size).replace("px", "").replace("pt", "") or 0)
    except ValueError:
        return 0.0


def _find_label(root):
    """The <text> holding the panel's own letter, or None.

    Three conditions together, because single letters are not rare in a plot: a
    cell type is called "B", and a matplotlib colour-bar title such as
    "-log10(FDR)" is written one character per <text>. The label is therefore the
    single alphabetic character that is (1) the largest such character, (2) the
    only one at that size, and (3) far larger than the panel's body text. Taking
    "the biggest letter" alone deleted the six letters of "log(FDR)".
    """
    vb = root.get("viewBox")
    if not vb:
        return None
    vx, vy, vw, vh = (float(v) for v in vb.split())
    sizes, singles = [], []
    for el in root.iter("{%s}text" % SVG_NS):
        txt = "".join(el.itertext()).strip()
        if not txt:
            continue
        size = _text_size(el)
        sizes.append(size)
        if len(txt) != 1 or not txt.isalpha():
            continue
        try:
            x, y = float(el.get("x")), float(el.get("y"))
        except (TypeError, ValueError):
            continue
        # a cropped panel keeps its siblings' letters in the markup, outside the
        # viewport where they never render; and a label sits in the top-left
        # corner, which an axis tick such as the "B" of B cells does not
        if not (vx <= x <= vx + vw and vy <= y <= vy + vh):
            continue
        # the label is at the top; some panels place it just left of a centred
        # title rather than hard against the corner, so allow the left third
        if (x - vx) > 0.30 * vw or (y - vy) > 0.20 * vh:
            continue
        singles.append((size, el))
    if not singles or not sizes:
        return None
    biggest = max(s for s, _ in singles)
    at_top = [el for s, el in singles if s >= biggest - 0.01]
    if biggest <= 0 or len(at_top) != 1:
        return None
    median = sorted(sizes)[len(sizes) // 2]
    if median > 0 and biggest < 1.15 * median:   # not set apart from body text
        return None
    return at_top[0]


def _strip_panel_letter(root):
    """Drop an embedded single-letter panel label before composition."""
    el = _find_label(root)
    if el is not None:
        el.getparent().remove(el)


# ------------------------------------------------------------------ renderers --
def render_svg(placed, width_mm, height_mm, out, label_pt=14):
    root = etree.Element("{%s}svg" % SVG_NS, nsmap={None: SVG_NS,
                                                    "xlink": "http://www.w3.org/1999/xlink"})
    root.set("width", f"{width_mm}mm")
    root.set("height", f"{height_mm:.2f}mm")
    root.set("viewBox", f"0 0 {width_mm * MM:.2f} {height_mm * MM:.2f}")
    bg = etree.SubElement(root, "{%s}rect" % SVG_NS)   # opaque white page
    bg.set("x", "0"); bg.set("y", "0")
    bg.set("width", f"{width_mm * MM:.2f}")
    bg.set("height", f"{height_mm * MM:.2f}")
    bg.set("fill", "#ffffff")
    for i, (L, path, x, y, s) in enumerate(placed):
        panel = etree.parse(path).getroot()
        _strip_panel_letter(panel)
        prefix = f"p{i}_"

        # Each source SVG is a self-contained document. Once several panels are
        # inlined into one document, reused ids and CSS class names become global
        # and can silently restyle or unclip neighbouring panels in Illustrator,
        # PowerPoint and Affinity Designer. Namespace both ids and classes before
        # copying any nodes into the assembled SVG.
        id_map = {}
        class_map = {}
        for el in panel.iter():
            old_id = el.get("id")
            if old_id:
                id_map[old_id] = prefix + old_id
                el.set("id", id_map[old_id])
            classes = el.get("class")
            if classes:
                new_classes = []
                for old_class in classes.split():
                    class_map.setdefault(old_class, prefix + old_class)
                    new_classes.append(class_map[old_class])
                el.set("class", " ".join(new_classes))

        def rewrite_refs(value):
            if not value:
                return value
            for old_id, new_id in id_map.items():
                value = value.replace(f"url(#{old_id})", f"url(#{new_id})")
                if value == f"#{old_id}":
                    value = f"#{new_id}"
            return value

        href_names = ("href", "{http://www.w3.org/1999/xlink}href")
        for el in panel.iter():
            for attr, value in list(el.attrib.items()):
                if "url(#" in value or attr in href_names:
                    el.set(attr, rewrite_refs(value))
            if el.tag == "{%s}style" % SVG_NS and el.text:
                css = el.text
                for old_class, new_class in class_map.items():
                    css = re.sub(rf"(?<![\w-])\.{re.escape(old_class)}(?![\w-])",
                                 f".{new_class}", css)
                for old_id, new_id in id_map.items():
                    css = css.replace(f"url(#{old_id})", f"url(#{new_id})")
                    css = re.sub(rf"(?<![\w-])#{re.escape(old_id)}(?![\w-])",
                                 f"#{new_id}", css)
                el.text = css
        # Unwrap the panel instead of nesting it: a nested <svg> establishes its own
        # viewport and clips anything that overflows, which cut the left-hand axis
        # titles and legends off several panels. Map its viewBox with a transform and
        # copy the children into a plain group, which does not clip.
        vb = panel.get("viewBox")
        w_mm, h_mm = _svg_size_mm(path)
        if vb:
            vx, vy, vw, vh = (float(v) for v in vb.split())
        else:
            vx = vy = 0.0
            vw, vh = w_mm * MM, h_mm * MM
        k = (w_mm * MM * s) / vw
        g = etree.SubElement(root, "{%s}g" % SVG_NS)
        g.set("id", f"panel_{L}")
        g.set("data-source", os.path.basename(path))
        # Clip to the panel's own viewBox, with a margin.
        #
        # A panel cut out of a larger drawing keeps every element of that drawing;
        # only the root <svg> viewport hid the rest, and unwrapping the panel into
        # a plain group throws that viewport away. Six of Figure 2's panels are
        # such cut-outs, and they painted their neighbours' plots across the whole
        # figure. A nested <svg> would clip them but also cuts the axis titles and
        # legends that sit a few points outside several other panels, so the clip
        # is drawn here with a margin wide enough to keep those.
        pad_x, pad_y = max(3.0, vw * 0.02), max(3.0, vh * 0.02)
        clip = etree.SubElement(root, "{%s}clipPath" % SVG_NS)
        clip.set("id", f"{prefix}panelclip")
        clip.set("clipPathUnits", "userSpaceOnUse")
        box = etree.SubElement(clip, "{%s}rect" % SVG_NS)
        box.set("x", f"{vx - pad_x:.3f}")
        box.set("y", f"{vy - pad_y:.3f}")
        box.set("width", f"{vw + 2 * pad_x:.3f}")
        box.set("height", f"{vh + 2 * pad_y:.3f}")
        g.set("clip-path", f"url(#{prefix}panelclip)")
        g.set("transform",
              f"translate({x * MM:.3f},{y * MM:.3f}) scale({k:.6f}) "
              f"translate({-vx:.3f},{-vy:.3f})")
        for child in list(panel):
            g.append(child)
        t = etree.SubElement(root, "{%s}text" % SVG_NS)
        t.set("x", f"{(x + 0.8) * MM:.2f}")
        t.set("y", f"{(y - 0.6) * MM:.2f}")
        t.set("style", f"font-family:Helvetica;font-weight:bold;font-size:{label_pt}px")
        t.set("fill", "#000000")
        t.text = L
    # The assembled SVG merges 15 panels, each bringing its own svglite stylesheet
    # into one document, where the rules then apply across panel boundaries. Write
    # the defaults onto the elements and drop the stylesheets, so the file renders
    # the same in Illustrator, a browser and PowerPoint. See flatten_css().
    from export_panels import flatten_css
    flatten_css(root)
    etree.ElementTree(root).write(out, pretty_print=False, xml_declaration=True,
                                  encoding="utf-8")


def _label_box_mm(svg_path):
    """Where the panel's own (now stale) letter sits, in the panel's own mm."""
    root = etree.parse(svg_path).getroot()
    vb = root.get("viewBox")
    w_mm, h_mm = _svg_size_mm(svg_path)
    if not vb:
        return None
    vx, vy, vw, vh = (float(v) for v in vb.split())
    unit = w_mm / vw                      # mm per user unit
    # the same element _strip_panel_letter removes from the SVG, so the cover drawn
    # over the PDF and the PNG lands on the letter that the SVG no longer has
    el = _find_label(root)
    if el is None:
        return None
    size = _text_size(el)
    try:
        lx, ly = float(el.get("x", 0)), float(el.get("y", 0))
    except (TypeError, ValueError):
        return None
    if size <= 0:
        return None
    pad = size * 0.30
    # the text baseline is at ly, so the glyph spans ly-size .. ly; clamp the cover
    # to the panel so it never spills onto the neighbour
    x0 = max(0.0, (lx - vx - pad)) * unit
    y0 = max(0.0, (ly - vy - size - pad)) * unit
    w = min((size + 2 * pad) * unit, w_mm - x0)
    h = min((size + 2 * pad) * unit, h_mm - y0)
    return (x0, y0, w, h)


def ink_box_mm(png, svg_path):
    """The panel letter's real extent in the rendered panel, in mm, or None.

    Font metrics alone are not enough: the box they give is anchored on the text
    origin, and matplotlib writes these labels with text-anchor middle, so the
    glyph can start before its own origin. Measuring the ink instead, and picking
    the blob nearest the origin, keeps the cover on the letter and off a centred
    panel title that may begin two millimetres away.
    """
    try:
        import numpy as np
        from PIL import Image
        from scipy import ndimage
    except ImportError:
        # The geometric SVG estimate remains a safe fallback on lightweight
        # export runtimes that do not bundle scipy.
        return None
    root = etree.parse(svg_path).getroot()
    el = _find_label(root)
    if el is None:
        return None
    vb = root.get("viewBox")
    if not vb:
        return None
    vx, vy, vw, vh = (float(v) for v in vb.split())
    w_mm, h_mm = _svg_size_mm(svg_path)
    unit = w_mm / vw
    size = _text_size(el) * unit
    try:
        ox = (float(el.get("x")) - vx) * unit
        oy = (float(el.get("y")) - vy) * unit          # baseline
    except (TypeError, ValueError):
        return None
    im = np.array(Image.open(png).convert("L"))
    sx, sy = im.shape[1] / w_mm, im.shape[0] / h_mm
    x0 = max(0, int((ox - 2.0 * size) * sx))
    x1 = min(im.shape[1], int((ox + 2.0 * size) * sx))
    y0 = max(0, int((oy - 1.6 * size) * sy))
    y1 = min(im.shape[0], int((oy + 0.6 * size) * sy))
    sub = im[y0:y1, x0:x1] < 128
    if not sub.any():
        return None
    lab, n = ndimage.label(sub)
    px, py = ox * sx - x0, (oy - 0.35 * size) * sy - y0
    best, best_d = None, None
    for i in range(1, n + 1):
        ys, xs = np.nonzero(lab == i)
        dx = max(xs.min() - px, px - xs.max(), 0)
        dy = max(ys.min() - py, py - ys.max(), 0)
        d = dx * dx + dy * dy
        if best_d is None or d < best_d:
            best, best_d = i, d
    ys, xs = np.nonzero(lab == best)
    # a letter can be more than one blob - the dot of an "i" sits above its stem -
    # so take every blob stacked over the chosen blob's own columns
    cols = set(range(xs.min(), xs.max() + 1))
    for i in range(1, n + 1):
        if i == best:
            continue
        oy_, ox_ = np.nonzero(lab == i)
        if cols & set(range(ox_.min(), ox_.max() + 1)):
            ys, xs = np.concatenate([ys, oy_]), np.concatenate([xs, ox_])
    pad_x, pad_y = 0.3 * sx, 0.3 * sy           # 0.3 mm of margin
    return ((x0 + xs.min() - pad_x) / sx, (y0 + ys.min() - pad_y) / sy,
            (xs.max() - xs.min() + 2 * pad_x) / sx, (ys.max() - ys.min() + 2 * pad_y) / sy)


def render_pdf(placed, width_mm, height_mm, out, label_pt=14):
    """Merge the panel PDFs, then lay a single overlay on top that whites out each
    panel's stale letter and draws the new one.

    The panel PDFs are merged directly rather than converting the composed SVG:
    svglib mis-renders matplotlib's nested <svg>/<defs>/<use> structures, drawing
    some panels two or three times over each other.
    """
    import io
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from pypdf import PdfWriter, PdfReader, Transformation

    writer = PdfWriter()
    page = writer.add_blank_page(width_mm * PT, height_mm * PT)
    bg = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    bg.patch.set_facecolor("white")
    bgbuf = io.BytesIO(); bg.savefig(bgbuf, format="pdf", facecolor="white")
    plt.close(bg); bgbuf.seek(0)
    page.merge_page(PdfReader(bgbuf).pages[0])
    for L, path, x, y, s in placed:
        if _raster_panel(path):
            continue                      # drawn as an image in the overlay below
        pdf = path[:-4] + ".pdf"
        if not os.path.exists(pdf):
            raise SystemExit(f"missing PDF panel: {pdf}")
        src = PdfReader(pdf).pages[0]
        h_src = float(src.mediabox.height)
        page.merge_transformed_page(
            src, Transformation().scale(s).translate(x * PT,
                                                     (height_mm - y) * PT - h_src * s))

    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    ax.set_xlim(0, width_mm); ax.set_ylim(height_mm, 0)
    fig.patch.set_alpha(0)
    for L, path, x, y, s in placed:
        if _raster_panel(path):
            import matplotlib.image as mpimg
            w_mm, h_mm = _svg_size_mm(path)
            ax.imshow(mpimg.imread(path[:-4] + ".png"), zorder=1,
                      extent=(x, x + w_mm * s, y + h_mm * s, y), aspect="auto")
        box = _label_box_mm(path)
        png_sib = os.path.splitext(path)[0] + ".png"
        if box and os.path.exists(png_sib):
            # the metric box is anchored on the text origin, which sits inside a
            # bold glyph; measuring the ink keeps the cover off neighbouring titles
            box = ink_box_mm(png_sib, path) or box
        if box:
            bx, by, bw, bh = box
            ax.add_patch(Rectangle((x + bx * s, y + by * s), bw * s, bh * s,
                                   facecolor="white", edgecolor="none", zorder=2))
        ax.text(x + 0.8, y - 0.6, L, fontsize=label_pt * 0.75, fontweight="bold",
                ha="left", va="bottom", zorder=3, family="Helvetica")
    # Dense UMAP/spatial panels are intentionally placed as raster images so the
    # assembled file remains usable in PowerPoint. Matplotlib otherwise embeds
    # those images at its 100 dpi figure default, which makes an otherwise-vector
    # PDF visibly soft. Match the publication PNG resolution here as well.
    buf = io.BytesIO(); fig.savefig(buf, format="pdf", transparent=True, dpi=600)
    plt.close(fig); buf.seek(0)
    page.merge_page(PdfReader(buf).pages[0])
    writer.write(out); writer.close()


def render_pdf_from_svg(svg_path, out, width_mm, height_mm):
    """Convert the final assembled SVG to PDF without merging font resources.

    Merging many independently generated panel PDFs can make identically named
    subset fonts collide, producing thick or broken glyphs in the assembled PDF.
    librsvg reads the already-namespaced final SVG and embeds its fonts cleanly.
    Explicit point dimensions retain the intended 180 mm publication width.
    """
    width_pt = width_mm * PT
    height_pt = height_mm * PT
    expr = (
        "library(rsvg); "
        f"rsvg_pdf({json.dumps(svg_path)}, {json.dumps(out)}, "
        f"width={width_pt:.6f}, height={height_pt:.6f})"
    )
    subprocess.run(["Rscript", "-e", expr], check=True, capture_output=True)


def render_png(pdf_path, out, width_mm=180.0, dpi=600):
    """Render the final SVG directly at publication resolution.

    ``sips`` enlarged a screen-resolution PDF raster, while Poppler can distort
    Type 3 fonts emitted by some R panels. Rendering the already assembled SVG
    with librsvg avoids both paths and preserves sharp type and line work.
    """
    px = int(round(width_mm / 25.4 * dpi))
    svg_path = os.path.splitext(pdf_path)[0] + ".svg"
    expr = (
        "library(rsvg); "
        f"rsvg_png({json.dumps(svg_path)}, {json.dumps(out)}, width={px})"
    )
    subprocess.run(["Rscript", "-e", expr], check=True, capture_output=True)
    # Set publication metadata without resampling the pixels.
    subprocess.run([
        "sips", "-s", "dpiWidth", str(dpi), "-s", "dpiHeight", str(dpi), out
    ], check=True, capture_output=True)
