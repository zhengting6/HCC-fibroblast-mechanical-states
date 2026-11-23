#!/usr/bin/env python3
"""Replot Block16: published model C-index comparison (master + individual panels).

Reads precomputed TSVs in data/ and writes new master+panel PNG/PDF files in figures/.
Does NOT recompute any analyses.
"""
from __future__ import annotations
import sys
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
BLOCK_DIR = PROJECT_ROOT / "results" / "block16_published_model_comparison"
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

# ---------- Data ----------
comp = pd.read_csv(DATA_DIR / "block16_model_comparison.tsv", sep="\t")
lit_val = pd.read_csv(DATA_DIR / "block16_lirijp_literature_validation_reference.tsv", sep="\t")

THIS_STUDY = "ThisStudy"
HIGHLIGHT = "#d7263d"
PUBLISHED = "#1f4e79"

# ---------- Panel A: TCGA C-index bar plot (this study vs published) ----------
def plot_tcga_cindex(ax):
    df = comp.dropna(subset=["tcga_lihc_cindex"]).copy()
    df["tcga_lihc_cindex"] = df["tcga_lihc_cindex"].astype(float)
    df = df.sort_values("tcga_lihc_cindex", ascending=True)
    colors = [HIGHLIGHT if c == THIS_STUDY else PUBLISHED for c in df["signature_code"]]
    ax.barh(df["signature_label"], df["tcga_lihc_cindex"], color=colors, edgecolor="black", linewidth=0.4)
    for y, v, code in zip(range(len(df)), df["tcga_lihc_cindex"], df["signature_code"]):
        ax.text(v + 0.005, y, f"{v:.3f}", va="center", fontsize=8,
                color=HIGHLIGHT if code == THIS_STUDY else "black",
                fontweight="bold" if code == THIS_STUDY else "normal")
    ax.axvline(0.5, color="grey", linestyle=":", linewidth=0.8)
    ax.set_xlim(0.45, max(df["tcga_lihc_cindex"]) * 1.08)
    ax.set_xlabel("TCGA-LIHC C-index")
    ax.set_title("A. TCGA-LIHC C-index: this study vs 10 published signatures")
    # add legend
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=HIGHLIGHT, label="This study"),
                       Patch(color=PUBLISHED, label="Published")],
              loc="lower right", frameon=False, fontsize=9)


# ---------- Panel B: validation cohort comparison (this study GSE14520 vs published LIRI-JP) ----------
def plot_validation(ax):
    pub = lit_val.dropna(subset=["published_validation_cindex"]).copy()
    pub["cindex"] = pub["published_validation_cindex"].astype(float)
    pub["label"] = pub["signature_label"]
    pub["color"] = PUBLISHED
    pub["cohort"] = pub["published_validation_cohort"]

    # this study (from comp table)
    this_row = comp[comp["signature_code"] == THIS_STUDY].iloc[0]
    this_val = float(this_row["this_study_validation_cindex_not_ranked"]) if pd.notna(
        this_row["this_study_validation_cindex_not_ranked"]) else None
    if this_val is None:
        # fallback: read summary.txt
        for line in (BLOCK_DIR / "summary.txt").read_text().splitlines():
            if line.startswith("gse14520_cindex_not_ranked"):
                this_val = float(line.split("\t")[1])
                break
    this_cohort = this_row.get("this_study_validation_cohort", "GSE14520")
    if not isinstance(this_cohort, str) or not this_cohort:
        this_cohort = "GSE14520"

    rows = pd.concat([
        pub[["label", "cindex", "color", "cohort"]],
        pd.DataFrame({"label": ["Mechanical-ML (this study)"], "cindex": [this_val],
                      "color": [HIGHLIGHT], "cohort": [this_cohort]}),
    ], ignore_index=True)
    rows = rows.sort_values("cindex", ascending=True)
    ax.barh(rows["label"], rows["cindex"], color=rows["color"], edgecolor="black", linewidth=0.4)
    for y, v, c, col in zip(range(len(rows)), rows["cindex"], rows["cohort"], rows["color"]):
        ax.text(v + 0.005, y, f"{v:.3f} ({c})", va="center", fontsize=8,
                color=HIGHLIGHT if col == HIGHLIGHT else "black",
                fontweight="bold" if col == HIGHLIGHT else "normal")
    ax.axvline(0.5, color="grey", linestyle=":", linewidth=0.8)
    ax.set_xlim(0.45, max(rows["cindex"]) * 1.10)
    ax.set_xlabel("Validation cohort C-index")
    ax.set_title("B. Validation: this study (GSE14520) vs published (LIRI-JP)")


# ---------- Panel C: published model rank ordering (extra panel) ----------
def plot_rank_summary(ax):
    df = comp.dropna(subset=["tcga_lihc_cindex"]).copy()
    df["tcga_lihc_cindex"] = df["tcga_lihc_cindex"].astype(float)
    df = df.sort_values("tcga_lihc_cindex", ascending=False).reset_index(drop=True)
    df["rank"] = df.index + 1
    colors = [HIGHLIGHT if c == THIS_STUDY else "#888888" for c in df["signature_code"]]
    ax.scatter(df["rank"], df["tcga_lihc_cindex"], c=colors, s=60, edgecolor="black", linewidth=0.4, zorder=3)
    ax.plot(df["rank"], df["tcga_lihc_cindex"], color="#bbbbbb", linewidth=0.8, zorder=2)
    for _, r in df.iterrows():
        offset = 0.008 if r["signature_code"] != THIS_STUDY else -0.012
        ax.annotate(r["signature_label"], (r["rank"], r["tcga_lihc_cindex"]),
                    xytext=(0, 6 if offset > 0 else -10), textcoords="offset points",
                    rotation=45, ha="left", fontsize=7,
                    color=HIGHLIGHT if r["signature_code"] == THIS_STUDY else "black",
                    fontweight="bold" if r["signature_code"] == THIS_STUDY else "normal")
    ax.set_xlabel("Rank (1 = best TCGA C-index)")
    ax.set_ylabel("TCGA-LIHC C-index")
    ax.set_title("C. Rank ordering on TCGA-LIHC")
    ax.set_xticks(df["rank"])


# ---------- Individual panels ----------
def save_individual(plot_fn, name, figsize=(8, 6)):
    fig, ax = plt.subplots(figsize=figsize)
    plot_fn(ax)
    fig.tight_layout()
    fig.savefig(FIG_DIR / f"Block16_panel_{name}.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"Block16_panel_{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote Block16_panel_{name}.png/pdf")


save_individual(plot_tcga_cindex, "A_TCGA_cindex_comparison", figsize=(9, 5.5))
save_individual(plot_validation, "B_validation_cohort_comparison", figsize=(9, 5.5))
save_individual(plot_rank_summary, "C_rank_ordering", figsize=(9, 5))

# ---------- Master figure: panels A + B ----------
fig, axes = plt.subplots(1, 2, figsize=(16, 6))
plot_tcga_cindex(axes[0])
plot_validation(axes[1])
fig.suptitle("Block 16 — Comparison against published HCC prognostic signatures",
             fontsize=14, fontweight="bold", y=1.02)
fig.tight_layout()
fig.savefig(FIG_DIR / "Block16_master_clean.png", dpi=600, bbox_inches="tight")
fig.savefig(FIG_DIR / "Block16_master_clean.pdf", bbox_inches="tight")
plt.close(fig)
print("wrote Block16_master_clean.png/pdf")
print("Done.")
