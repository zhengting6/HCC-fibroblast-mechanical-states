#!/usr/bin/env python3
"""Replot Block17: gene/risk-score x clinical-feature association (master + individual panels).

Reads precomputed TSVs in data/ and writes new master+panel PNG/PDF files in figures/.
Does NOT recompute any analyses.
"""
from __future__ import annotations
import ast
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl


def find_project_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in [here, *here.parents]:
        if (cand / "analysis").is_dir() and (cand / "data").is_dir():
            return cand
    raise RuntimeError("Cannot find project root")


PROJECT_ROOT = find_project_root()
BLOCK_DIR = PROJECT_ROOT / "results" / "block17_gene_risk_clinical_association"
DATA_DIR = BLOCK_DIR / "data"
FIG_DIR = BLOCK_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "Helvetica",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

GENES = ["VEGFA", "LAMB1", "RAC1", "PLOD1"]

df = pd.read_csv(DATA_DIR / "block17_tcga_clinical_risk_gene.tsv", sep="\t")
risk_stats = pd.read_csv(DATA_DIR / "block17_risk_feature_stats.tsv", sep="\t")
gene_stats = pd.read_csv(DATA_DIR / "block17_gene_feature_stats.tsv", sep="\t")

GROUP_ORDERS = {
    "stage_group": ["I", "II", "III/IV"],
    "t_group": ["T1", "T2", "T3/T4"],
    "gender_group": ["Female", "Male"],
    "age_group": ["<=60", ">60"],
}
PRETTY = {
    "stage_group": "AJCC Stage",
    "t_group": "Pathologic T",
    "gender_group": "Sex",
    "age_group": "Age group",
}

HIGH = "#d7263d"
LOW = "#1f4e79"


def get_p(feature, stats_df, gene=None):
    if gene is not None:
        r = stats_df[(stats_df["feature"] == feature) & (stats_df["gene_symbol"] == gene)]
    else:
        r = stats_df[stats_df["feature"] == feature]
    if r.empty:
        return np.nan, np.nan
    return float(r["p_value"].iloc[0]), float(r["fdr"].iloc[0])


def fmt_p(p):
    if not np.isfinite(p):
        return "p = NA"
    if p < 1e-4:
        return f"p = {p:.1e}"
    return f"p = {p:.3g}"


# ---------- Panel A: risk_score boxplot by stage_group and t_group ----------
def plot_risk_boxes(ax, feature):
    order = [g for g in GROUP_ORDERS[feature] if g in df[feature].dropna().unique()]
    data = [df.loc[df[feature] == g, "scaled_risk"].dropna().values for g in order]
    bp = ax.boxplot(data, labels=order, patch_artist=True, widths=0.55,
                    medianprops=dict(color="black", linewidth=1.2))
    cmap = plt.cm.viridis(np.linspace(0.15, 0.85, len(order)))
    for patch, c in zip(bp["boxes"], cmap):
        patch.set_facecolor(c); patch.set_alpha(0.75); patch.set_edgecolor("black")
    # jitter points
    rng = np.random.default_rng(7)
    for i, vals in enumerate(data, start=1):
        x = rng.normal(i, 0.06, size=len(vals))
        ax.scatter(x, vals, s=8, color="black", alpha=0.35, zorder=3)
    p, fdr = get_p(feature, risk_stats)
    ax.set_title(f"{PRETTY[feature]}\n{fmt_p(p)}  (FDR = {fdr:.2g})", fontsize=10)
    ax.set_ylabel("Scaled risk score")
    ax.set_xlabel("")


def panel_A_risk_boxes(fig=None, axes=None):
    standalone = fig is None
    if standalone:
        fig, axes = plt.subplots(1, 2, figsize=(8, 4.5))
    plot_risk_boxes(axes[0], "stage_group")
    plot_risk_boxes(axes[1], "t_group")
    if standalone:
        fig.suptitle("A. Risk score stratified by clinical stage / T", fontweight="bold")
        fig.tight_layout()
    return fig


# ---------- Panel B: heatmap of median scaled gene expression by stage_group ----------
def plot_gene_stage_heatmap(ax, feature="stage_group"):
    order = [g for g in GROUP_ORDERS[feature] if g in df[feature].dropna().unique()]
    mat = np.zeros((len(GENES), len(order)))
    for i, gene in enumerate(GENES):
        for j, grp in enumerate(order):
            mat[i, j] = df.loc[df[feature] == grp, gene].median()
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r",
                   vmin=-max(abs(mat.min()), abs(mat.max())),
                   vmax=max(abs(mat.min()), abs(mat.max())))
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order)
    ax.set_yticks(range(len(GENES))); ax.set_yticklabels(GENES)
    # overlay numeric values
    for i in range(len(GENES)):
        for j in range(len(order)):
            ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=9,
                    color="white" if abs(mat[i, j]) > 0.4 else "black")
    # p-value annotations per gene
    for i, gene in enumerate(GENES):
        p, fdr = get_p(feature, gene_stats, gene=gene)
        ax.text(len(order) - 0.4, i, f"  FDR={fdr:.2g}", va="center", fontsize=8)
    ax.set_title(f"B. Median scaled expression of key genes by {PRETTY[feature]}")
    cbar = plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cbar.ax.set_ylabel("Median scaled expression", fontsize=8)


# ---------- Panel C: gene-level boxplot by stage for the 4 model genes ----------
def panel_C_gene_boxes(fig=None, axes=None, feature="stage_group"):
    standalone = fig is None
    if standalone:
        fig, axes = plt.subplots(1, 4, figsize=(13, 4))
    order = [g for g in GROUP_ORDERS[feature] if g in df[feature].dropna().unique()]
    cmap = plt.cm.viridis(np.linspace(0.15, 0.85, len(order)))
    for ax, gene in zip(axes, GENES):
        data = [df.loc[df[feature] == g, gene].dropna().values for g in order]
        bp = ax.boxplot(data, labels=order, patch_artist=True, widths=0.55,
                        medianprops=dict(color="black", linewidth=1.2))
        for patch, c in zip(bp["boxes"], cmap):
            patch.set_facecolor(c); patch.set_alpha(0.75); patch.set_edgecolor("black")
        p, fdr = get_p(feature, gene_stats, gene=gene)
        ax.set_title(f"{gene}\nFDR = {fdr:.2g}", fontsize=10)
        ax.set_ylabel("Scaled expression" if gene == GENES[0] else "")
    if standalone:
        fig.suptitle(f"C. Gene expression by {PRETTY[feature]}", fontweight="bold")
        fig.tight_layout()
    return fig


# ---------- Panel D: bar chart of FDR (-log10) for risk-score × all clinical features ----------
def panel_D_significance_bar(ax):
    feats = ["stage_group", "t_group", "gender_group", "age_group"]
    vals = []
    for f in feats:
        p, fdr = get_p(f, risk_stats)
        vals.append(-np.log10(fdr) if np.isfinite(fdr) and fdr > 0 else 0.0)
    colors = ["#d7263d" if v > -np.log10(0.05) else "#888888" for v in vals]
    ax.bar([PRETTY[f] for f in feats], vals, color=colors, edgecolor="black", linewidth=0.4)
    ax.axhline(-np.log10(0.05), color="grey", linestyle=":", linewidth=0.8)
    ax.set_ylabel(r"-log$_{10}$(FDR)")
    ax.set_title("D. Risk-score association with clinical features")
    ax.tick_params(axis="x", rotation=20)


# ---------- Save individuals ----------
def save_individual(plot_fn, name, figsize):
    if isinstance(plot_fn, tuple):
        fn, kwargs = plot_fn
    else:
        fn, kwargs = plot_fn, {}
    fig = plt.figure(figsize=figsize)
    ax = fig.add_subplot(111)
    fn(ax, **kwargs) if "feature" not in kwargs or callable(fn) else fn(ax)
    fig.tight_layout()
    fig.savefig(FIG_DIR / f"Block17_panel_{name}.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"Block17_panel_{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote Block17_panel_{name}.png/pdf")


# Risk boxes individual - need two subpanels in one
def save_risk_boxes_individual():
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5))
    plot_risk_boxes(axes[0], "stage_group")
    plot_risk_boxes(axes[1], "t_group")
    fig.suptitle("Risk score by clinical stage / T", fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "Block17_panel_A_risk_by_stage_T.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / "Block17_panel_A_risk_by_stage_T.pdf", bbox_inches="tight")
    plt.close(fig)
    print("  wrote Block17_panel_A_risk_by_stage_T.png/pdf")


def save_heatmap_individual():
    fig, ax = plt.subplots(figsize=(7, 4.5))
    plot_gene_stage_heatmap(ax, "stage_group")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "Block17_panel_B_gene_expr_stage_heatmap.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / "Block17_panel_B_gene_expr_stage_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)
    print("  wrote Block17_panel_B_gene_expr_stage_heatmap.png/pdf")


def save_gene_boxes_individual(feature):
    fig, axes = plt.subplots(1, 4, figsize=(13, 4))
    order = [g for g in GROUP_ORDERS[feature] if g in df[feature].dropna().unique()]
    cmap = plt.cm.viridis(np.linspace(0.15, 0.85, len(order)))
    for ax, gene in zip(axes, GENES):
        data = [df.loc[df[feature] == g, gene].dropna().values for g in order]
        bp = ax.boxplot(data, labels=order, patch_artist=True, widths=0.55,
                        medianprops=dict(color="black", linewidth=1.2))
        for patch, c in zip(bp["boxes"], cmap):
            patch.set_facecolor(c); patch.set_alpha(0.75); patch.set_edgecolor("black")
        p, fdr = get_p(feature, gene_stats, gene=gene)
        ax.set_title(f"{gene}\nFDR = {fdr:.2g}", fontsize=10)
        ax.set_ylabel("Scaled expression" if gene == GENES[0] else "")
    fig.suptitle(f"Gene expression by {PRETTY[feature]}", fontweight="bold")
    fig.tight_layout()
    nm = "C_gene_expr_by_stage" if feature == "stage_group" else "D_gene_expr_by_T"
    fig.savefig(FIG_DIR / f"Block17_panel_{nm}.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"Block17_panel_{nm}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote Block17_panel_{nm}.png/pdf")


def save_sig_bar_individual():
    fig, ax = plt.subplots(figsize=(6.5, 4))
    panel_D_significance_bar(ax)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "Block17_panel_E_risk_clinical_fdr.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / "Block17_panel_E_risk_clinical_fdr.pdf", bbox_inches="tight")
    plt.close(fig)
    print("  wrote Block17_panel_E_risk_clinical_fdr.png/pdf")


save_risk_boxes_individual()
save_heatmap_individual()
save_gene_boxes_individual("stage_group")
save_gene_boxes_individual("t_group")
save_sig_bar_individual()

# ---------- Master figure ----------
fig = plt.figure(figsize=(14, 9))
gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.35,
                       width_ratios=[1, 1, 1.2], height_ratios=[1, 1])
axA1 = fig.add_subplot(gs[0, 0])
axA2 = fig.add_subplot(gs[0, 1])
plot_risk_boxes(axA1, "stage_group")
plot_risk_boxes(axA2, "t_group")
axB = fig.add_subplot(gs[0, 2])
plot_gene_stage_heatmap(axB, "stage_group")
# bottom: gene boxes by stage (4 panels)
for i, gene in enumerate(GENES):
    ax = fig.add_subplot(gs[1, :].subgridspec(1, 4)[0, i])
    order = [g for g in GROUP_ORDERS["stage_group"] if g in df["stage_group"].dropna().unique()]
    data = [df.loc[df["stage_group"] == g, gene].dropna().values for g in order]
    bp = ax.boxplot(data, labels=order, patch_artist=True, widths=0.55,
                    medianprops=dict(color="black", linewidth=1.2))
    cmap = plt.cm.viridis(np.linspace(0.15, 0.85, len(order)))
    for patch, c in zip(bp["boxes"], cmap):
        patch.set_facecolor(c); patch.set_alpha(0.75); patch.set_edgecolor("black")
    p, fdr = get_p("stage_group", gene_stats, gene=gene)
    ax.set_title(f"{gene} (FDR={fdr:.2g})", fontsize=9)
    if i == 0:
        ax.set_ylabel("Scaled expression")

fig.suptitle("Block 17 — Risk score & key genes vs clinical features",
             fontsize=14, fontweight="bold", y=0.995)
fig.savefig(FIG_DIR / "Block17_master_clean.png", dpi=600, bbox_inches="tight")
fig.savefig(FIG_DIR / "Block17_master_clean.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote Block17_master_clean.png/pdf")
print("Done.")
