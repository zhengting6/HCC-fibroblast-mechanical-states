"""
Shared Nature Communications figure style.

One theme for main and supplementary panels, tuned for legibility at 180 mm.

Design rules:
- Arial, editable fonts (pdf.fonttype=42), sizes tuned for 180 mm print.
- Minimal spines (left/bottom only), no chartjunk, no 3D, no rainbow.
- Locked palette; Fibroblast / HMS carry the warm "mechanical" hue to
  thread the mechanical-force theme across every figure.
- Bold lowercase panel letters (a, b, c), top-left.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# ---- locked palette -------------------------------------------------------
MECH = "#C44E52"          # mechanical-force accent (HMS / high signal)
STATE_COLORS  = {"HMS": "#C44E52", "MMS": "#8A8A8A", "LMS": "#4A7CA8"}
RISK_COLORS   = {"High": "#C44E52", "Low": "#2E8B8B", "high": "#C44E52", "low": "#2E8B8B"}
TISSUE_COLORS = {"Tumor": "#E07B5A", "HCC": "#E07B5A", "Normal": "#5BA3C7",
                  "Control": "#5BA3C7", "Adjacent": "#5BA3C7", "PVTT": "#9C8AA5", "Lymph": "#B0A160"}
# cell types — Fibroblast (key cell) in a warm rose tying to the mechanical theme
CELLTYPE_COLORS = {
    "Fibroblast": "#C1666B", "Endothelial": "#6A8EAE", "Hepatocyte": "#7FB069",
    "Myeloid": "#E3A857", "T/NK": "#8E7CC3", "T_NK": "#8E7CC3", "B": "#5BC0BE",
}
# sequential colormap for mechanical / score UMAPs (light -> deep mechanical red)
MECH_CMAP = LinearSegmentedColormap.from_list(
    "mech", ["#F3ECEA", "#E9C4B4", "#E07B5A", "#C44E52", "#7B2233"])
TRS_CMAP  = LinearSegmentedColormap.from_list(
    "trs", ["#EEF2F4", "#A8C4D8", "#4A7CA8", "#2E5172", "#17304A"])

# ---- typography sizes (pt @ final 180 mm) ---------------------------------
PT = dict(label=6.0, tick=5.5, title=7.0, panel=9.0, annot=5.5, big=8.0)


def apply_nc_theme():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "pdf.fonttype": 42, "ps.fonttype": 42,          # editable TrueType
        "svg.fonttype": "none",
        "figure.dpi": 200, "savefig.dpi": 600,
        "figure.facecolor": "white", "savefig.facecolor": "white",
        "axes.facecolor": "white",
        "axes.edgecolor": "#333333", "axes.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlesize": PT["title"], "axes.titleweight": "bold",
        "axes.titlecolor": "#222222", "axes.titlepad": 3.0,
        "axes.labelsize": PT["label"], "axes.labelcolor": "#222222",
        "axes.labelpad": 2.0,
        "xtick.labelsize": PT["tick"], "ytick.labelsize": PT["tick"],
        "xtick.color": "#333333", "ytick.color": "#333333",
        "xtick.major.size": 2.0, "ytick.major.size": 2.0,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "legend.fontsize": PT["annot"], "legend.frameon": False,
        "legend.handlelength": 1.1, "legend.handletextpad": 0.5,
        "legend.columnspacing": 0.9, "legend.labelspacing": 0.3,
        "lines.linewidth": 1.0, "lines.markersize": 3.0,
        "patch.linewidth": 0.5,
        "axes.titlelocation": "center",
    })


_PANELS = []   # registry of (ax, letter) so savefig() can also export single panels


def panel_label(ax, letter, dx=0.0, dy=0.0):
    """Bold panel letter just outside each panel's top-left corner, in FIGURE
    coordinates. Anchored to ax.get_position() (the allocated box), so every
    panel's letter aligns identically and never overlaps the title, the y-axis
    labels or the data. dx/dy are optional fine-tune offsets (fig fraction).
    Requires fixed-position gridspec (no tight/constrained layout reflow).
    Also registers the panel so savefig() can export it as a standalone image."""
    fig = ax.figure
    pos = ax.get_position()
    fig.text(pos.x0 - 0.004 + dx, pos.y1 + 0.012 + dy, letter,
             fontsize=PT["panel"], fontweight="bold",
             va="bottom", ha="right", color="#111111", zorder=1000)
    _PANELS.append((ax, letter))


def clean(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=2.0, width=0.6)
    return ax


def square_heatmap(ax, M, vmin, vmax, cmap="RdBu_r", smin=0.34, smax=0.96):
    """corrplot-style heatmap: each cell of DataFrame M as a square sized by
    |value| and coloured by value (paper-style replacement for a flat imshow on
    correlation matrices). Row 0 of M is drawn at the top. Sets axis limits, tick
    POSITIONS and hides spines; the caller sets tick LABELS (e.g. italic genes)
    and adds a colorbar from the returned ScalarMappable."""
    import numpy as _np
    nr, nc = M.shape
    norm = mpl.colors.Normalize(vmin, vmax); cm = plt.get_cmap(cmap)
    rng = max(abs(vmin), abs(vmax)) or 1.0
    V = M.values
    for yi in range(nr):
        for xi in range(nc):
            v = V[yi, xi]
            if v is None or (isinstance(v, float) and _np.isnan(v)):
                continue
            s = smin + (smax - smin) * min(abs(v) / rng, 1.0)
            y = nr - 1 - yi
            rgba = cm(norm(v))
            ax.add_patch(plt.Rectangle((xi - s / 2, y - s / 2), s, s,
                                       facecolor=rgba, edgecolor="none"))
            if nr * nc <= 200:
                lum = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
                ax.text(xi, y, f"{v:.2f}", ha="center", va="center", fontsize=3.5,
                        color="white" if lum < 0.48 else "#222222")
    ax.set_xlim(-0.6, nc - 0.4); ax.set_ylim(-0.6, nr - 0.4)
    ax.set_xticks(range(nc)); ax.set_yticks(range(nr))
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    return mpl.cm.ScalarMappable(norm=norm, cmap=cm)


def umap_axes(ax):
    """Bare UMAP axes: tiny corner arrows instead of a full frame."""
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_aspect("equal")
    # small UMAP axis indicator, bottom-left
    ax.annotate("", xy=(0.13, 0.02), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555"))
    ax.annotate("", xy=(0.02, 0.13), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555"))
    ax.text(0.15, 0.015, "UMAP1", transform=ax.transAxes, fontsize=4.6, color="#555", va="center")
    ax.text(0.025, 0.16, "UMAP2", transform=ax.transAxes, fontsize=4.6, color="#555", rotation=90, va="bottom")
    return ax


def export_panels(fig, outdir, prefix, pad=0.05):
    """Save every registered panel of `fig` as a standalone PDF+PNG (vector-cropped
    from the composite). Each panel's colorbar/legend axes are detected by nearest-
    centre assignment and included, and the panel letter is captured by the top pad."""
    import os
    from matplotlib.transforms import Bbox
    os.makedirs(outdir, exist_ok=True)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fw, fh = fig.get_size_inches()
    panels = [(ax, l) for ax, l in _PANELS if ax.figure is fig]
    pax = {ax for ax, _ in panels}

    def centre(a):
        p = a.get_position(); return ((p.x0 + p.x1) / 2.0, (p.y0 + p.y1) / 2.0)

    # assign each non-panel axis (colorbars etc.) to its nearest panel
    assign = {ax: [] for ax, _ in panels}
    for e in fig.axes:
        if e in pax:
            continue
        ec = centre(e)
        nearest = min(panels, key=lambda al: (centre(al[0])[0] - ec[0]) ** 2
                      + (centre(al[0])[1] - ec[1]) ** 2)[0]
        assign[nearest].append(e)

    for ax, letter in panels:
        boxes = [ax.get_tightbbox(r)]
        for e in assign[ax]:
            try:
                boxes.append(e.get_tightbbox(r))
            except Exception:
                pass
        bb = Bbox.union(boxes).transformed(fig.dpi_scale_trans.inverted())  # inches
        x0 = max(0, bb.x0 - pad); y0 = max(0, bb.y0 - pad)
        x1 = min(fw, bb.x1 + pad); y1 = min(fh, bb.y1 + pad + 0.12)         # +top for the letter
        box = Bbox.from_extents(x0, y0, x1, y1)
        fig.savefig(f"{outdir}/{prefix}_{letter}.pdf", bbox_inches=box)
        fig.savefig(f"{outdir}/{prefix}_{letter}.png", bbox_inches=box, dpi=600)
    return len(panels)


def savefig(fig, path_png, path_pdf=None, panels=True):
    fig.savefig(path_png, bbox_inches="tight", pad_inches=0.04)
    if path_pdf:
        fig.savefig(path_pdf, bbox_inches="tight", pad_inches=0.04)
    if panels:
        import os
        stem = os.path.splitext(path_png)[0]
        try:
            n = export_panels(fig, stem + "_panels", os.path.basename(stem))
            print(f"  + {n} single panels -> {os.path.basename(stem)}_panels/")
        except Exception as ex:
            print(f"  [panel export skipped: {ex}]")
    _PANELS[:] = [(a, l) for a, l in _PANELS if a.figure is not fig]


def render_standalone(panels, outdir, prefix, dpi=600):
    """Render each panel as its OWN independent figure — a true from-data code
    render, NOT a crop of the composite (so nothing from a neighbour panel can
    bleed in). `panels` is a list of (letter, draw, ref_ax) where:
      * draw(ax)  re-draws that one panel onto a fresh axes; it MUST be
                  figure-agnostic — use ax.figure.colorbar(...) / ax.figure.legend
                  rather than the module-level composite `fig`.
      * ref_ax    is the panel's axes in the composite, used only to size the
                  standalone figure to the panel's physical size there, so the
                  standalone matches the composite panel's look (fonts, aspect).
    Saves <outdir>/<prefix>_<letter>.{svg,pdf,png}. Returns how many were written."""
    import os
    os.makedirs(outdir, exist_ok=True)
    written = 0
    for letter, draw, ref_ax in panels:
        pos = ref_ax.get_position()
        fw, fh = ref_ax.figure.get_size_inches()
        w_in = max(1.4, pos.width * fw)       # panel's physical size in composite
        h_in = max(1.2, pos.height * fh)
        # /0.77 headroom turns the default subplot inset back into ~composite size,
        # keeping font-to-panel proportions the same as in the composite
        f = plt.figure(figsize=(w_in / 0.77, h_in / 0.76))
        a = f.add_subplot(111)
        draw(a)
        # When these panels are recomposed into a different figure the letter they
        # had here is wrong, and matplotlib draws it as glyph paths that cannot be
        # removed from the SVG afterwards. NC_PANEL_NO_LABEL=1 leaves it off so the
        # assembler can draw the new letter itself.
        if os.environ.get("NC_PANEL_NO_LABEL") != "1":
            panel_label(a, letter)
        f.savefig(f"{outdir}/{prefix}_{letter}.pdf", bbox_inches="tight", pad_inches=0.03)
        f.savefig(f"{outdir}/{prefix}_{letter}.png", bbox_inches="tight", pad_inches=0.03, dpi=dpi)
        f.savefig(f"{outdir}/{prefix}_{letter}.svg", bbox_inches="tight", pad_inches=0.03)
        plt.close(f)
        _PANELS[:] = [(ax, l) for ax, l in _PANELS if ax.figure is not f]
        written += 1
    print(f"  + {written} standalone single panels -> {os.path.basename(outdir)}/")
    return written
