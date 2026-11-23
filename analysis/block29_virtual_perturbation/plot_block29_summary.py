#!/usr/bin/env python3
"""Block29 final figure from real scTenifoldKnk/Geneformer result tables."""

from __future__ import annotations

import textwrap
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy.stats import rankdata


def find_project_root() -> Path:
    for start in [Path(__file__).resolve(), Path.cwd().resolve()]:
        base = start if start.is_dir() else start.parent
        for path in [base, *base.parents]:
            if (path / "analysis").is_dir() and (path / "data").is_dir():
                return path
    raise FileNotFoundError("Could not locate project root.")


ROOT = find_project_root()
BD = ROOT / "results" / "block29_virtual_perturbation"
DATA = BD / "data"
ENRICH = BD / "enrichment"
FIG = BD / "figures"
FIG.mkdir(parents=True, exist_ok=True)

PG = (
    pd.read_csv(ROOT / "results/block15_101_machine_learning/data/block15_final_model_features.tsv", sep="\t")[
        "gene_symbol"
    ]
    .astype(str)
    .tolist()
)
preferred = ["VEGFA", "LAMB1", "RAC1", "PLOD1"]
PG = [g for g in preferred if g in PG] + [g for g in PG if g not in preferred]

COLORS = {
    "VEGFA": "#cf3f4f",
    "LAMB1": "#2f6f9f",
    "RAC1": "#f0832b",
    "PLOD1": "#40a85a",
}
BG = "#fbfbf8"
GRID = "#e7e9ec"
TEXT = "#202124"


def wrap(text: str, width: int = 30) -> str:
    return "\n".join(textwrap.wrap(str(text), width=width, break_long_words=False))


def style_ax(ax, grid: bool = True) -> None:
    ax.set_facecolor(BG)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#333333")
    ax.spines["bottom"].set_color("#333333")
    ax.tick_params(colors=TEXT, labelsize=8)
    if grid:
        ax.grid(color=GRID, linewidth=0.65, zorder=0)


def panel_title(ax, text: str) -> None:
    ax.set_title(text, loc="left", fontsize=12.5, weight="bold", color=TEXT, pad=8)


def refresh_expression_rank_shift_tables() -> None:
    """Recompute Geneformer KD rank-shift tables from real expression ranks.

    The original rank-shift panel used a first-cell sequence-position proxy,
    which can collapse weakly expressed targets such as LAMB1 onto x=0.  The
    specified method asks for expression ranking comparison, so this uses all cells:
    original log1p expression ranks versus target-gene expression set to zero.
    """
    matrix_file = DATA / "block29_count_submatrix.tsv"
    if not matrix_file.exists():
        return
    expr = pd.read_csv(matrix_file, sep="\t", index_col=0)
    available_pg = [g for g in PG if g in expr.index]
    if not available_pg:
        return

    genes = expr.index.astype(str).to_numpy()
    values = np.log1p(expr.to_numpy(dtype=float)).T  # cells x genes
    original_rank = np.vstack([rankdata(-row, method="average") for row in values])
    original_mean = original_rank.mean(axis=0)
    original_expr_mean = values.mean(axis=0)
    original_detected = (values > 0).mean(axis=0)

    for target in available_pg:
        target_idx = int(np.where(genes == target)[0][0])
        kd_values = values.copy()
        kd_values[:, target_idx] = 0.0
        kd_rank = np.vstack([rankdata(-row, method="average") for row in kd_values])
        kd_mean = kd_rank.mean(axis=0)
        rank_shift = original_mean - kd_mean
        abs_rank_shift_cell = np.abs(original_rank - kd_rank)

        out = pd.DataFrame(
            {
                "gene": genes,
                "rank_position": original_mean,
                "kd_rank_position": kd_mean,
                "mean_rank_shift": rank_shift,
                "mean_abs_rank_shift": abs_rank_shift_cell.mean(axis=0),
                "affected_cell_fraction": (abs_rank_shift_cell > 0).mean(axis=0),
                "mean_log1p_expression": original_expr_mean,
                "detected_fraction": original_detected,
                "is_target": genes == target,
            }
        )
        out = out[out["gene"] != target].copy()
        out = out.sort_values(
            ["mean_abs_rank_shift", "affected_cell_fraction", "mean_log1p_expression"],
            ascending=[False, False, False],
        )
        out.head(80).to_csv(DATA / f"block29_geneformer_ranking_change_{target}.tsv", sep="\t", index=False)


def refresh_geneformer_percell_summary() -> None:
    rows = []
    for gene in PG:
        path = DATA / f"block29_geneformer_percell_{gene}.tsv"
        if not path.exists():
            continue
        df = pd.read_csv(path, sep="\t")
        values = pd.to_numeric(df["cosine_distance"], errors="coerce").dropna()
        rows.append(
            {
                "gene": gene,
                "n_cells": int(len(values)),
                "mean_cosine_dist": float(values.mean()) if len(values) else np.nan,
                "std_cosine_dist": float(values.std(ddof=1)) if len(values) > 1 else 0.0,
                "median_cosine_dist": float(values.median()) if len(values) else np.nan,
                "max_cosine_dist": float(values.max()) if len(values) else np.nan,
            }
        )
    if rows:
        pd.DataFrame(rows).to_csv(DATA / "block29_geneformer_percell_summary.tsv", sep="\t", index=False)


def read_sct(gene: str) -> pd.DataFrame:
    df = pd.read_csv(DATA / f"block29_sctenifoldknk_{gene}_perturbed_genes.tsv", sep="\t")
    for col in ["distance", "Z", "FC", "p.value", "p.adj", "chi2_stat"]:
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    df["raw_p"] = df["p.value"].clip(lower=1e-300, upper=1.0)
    df["neglog10_p"] = -np.log10(df["raw_p"])
    df["top10"] = False
    top_idx = df.sort_values(["FC", "chi2_stat"], ascending=[False, False]).head(10).index
    df.loc[top_idx, "top10"] = True
    return df.sort_values(["FC", "chi2_stat"], ascending=[False, False]).reset_index(drop=True)


def read_enrich(gene: str) -> pd.DataFrame:
    frames = []
    for label, name in [
        ("GO BP", f"block29_GO_BP_{gene}.tsv"),
        ("GO CC", f"block29_GO_CC_{gene}.tsv"),
        ("GO MF", f"block29_GO_MF_{gene}.tsv"),
        ("KEGG", f"block29_KEGG_{gene}.tsv"),
    ]:
        path = ENRICH / name
        if not path.exists():
            continue
        df = pd.read_csv(path, sep="\t")
        if df.empty:
            continue
        df = df.copy()
        df["source"] = label
        df["p.adjust"] = pd.to_numeric(df["p.adjust"], errors="coerce").fillna(1.0)
        df["score"] = -np.log10(df["p.adjust"].clip(lower=1e-300, upper=1.0))
        frames.append(df)
    if not frames:
        return pd.DataFrame(columns=["Description", "source", "score"])
    return pd.concat(frames, ignore_index=True).sort_values(["p.adjust", "Description"]).head(5)


def plot_volcano(ax, gene: str, df: pd.DataFrame, label: str) -> None:
    color = COLORS.get(gene, "#777777")
    ax.scatter(df["Z"], df["neglog10_p"], s=13, color="#d4d7db", alpha=0.72, edgecolors="none", zorder=2)
    sig = df["p.value"] < 0.05
    ax.scatter(df.loc[sig, "Z"], df.loc[sig, "neglog10_p"], s=18, color=color, alpha=0.55, edgecolors="none", zorder=3)
    top = df[df["top10"]].copy()
    ax.scatter(top["Z"], top["neglog10_p"], s=46, color=color, edgecolors="white", linewidths=0.6, zorder=5)
    ax.axhline(-np.log10(0.05), linestyle="--", linewidth=0.9, color="#c45a5a", alpha=0.8)
    ax.axvline(2, linestyle="--", linewidth=0.9, color="#6e79d9", alpha=0.75)
    label_top = top.sort_values(["FC", "chi2_stat"], ascending=[False, False]).head(5)
    offsets = [(6, 7), (6, -9), (-24, 8), (-26, -9), (8, 16)]
    for (_, row), off in zip(label_top.iterrows(), offsets):
        ax.annotate(
            row["gene"],
            (row["Z"], row["neglog10_p"]),
            xytext=off,
            textcoords="offset points",
            fontsize=7.2,
            color=TEXT,
            arrowprops=dict(arrowstyle="-", color="#777777", linewidth=0.45),
        )
    raw_n = int((df["p.value"] < 0.05).sum())
    fdr_n = int((df["p.adj"] < 0.05).sum())
    ax.text(
        0.97,
        0.05,
        f"raw p<0.05: {raw_n}\nFDR<0.05: {fdr_n}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.4,
        weight="bold",
        color=color,
        bbox=dict(facecolor="white", edgecolor="#e1e4e8", boxstyle="round,pad=0.32", alpha=0.86),
    )
    panel_title(ax, f"{label}. {gene} pseudo-KO")
    ax.set_xlabel("Z-score", fontsize=8.5)
    ax.set_ylabel("-log10(raw chi-square p)", fontsize=8.5)
    ymax = min(max(df["neglog10_p"].quantile(0.995) * 1.18, 3.2), 18)
    ax.set_ylim(0, ymax)
    ax.set_xlim(max(0, df["Z"].min() - 0.2), df["Z"].quantile(0.995) + 0.5)
    style_ax(ax)


def plot_top_heatmap(ax, sct: dict[str, pd.DataFrame]) -> None:
    top_genes = []
    for gene in PG:
        top_genes.extend(sct[gene].head(10)["gene"].tolist())
    ordered = []
    for g in top_genes:
        if g not in ordered:
            ordered.append(g)
    ordered = ordered[:22]
    mat = pd.DataFrame(index=ordered, columns=PG, dtype=float)
    for gene in PG:
        df = sct[gene].set_index("gene")
        for row_gene in ordered:
            if row_gene in df.index:
                mat.loc[row_gene, gene] = df.loc[row_gene, "FC"]
    values = mat.fillna(0).to_numpy(float)
    vmax = max(np.nanpercentile(values[values > 0], 96) if np.any(values > 0) else 1, 1)
    cmap = LinearSegmentedColormap.from_list("cream_fire", ["#fff7d6", "#ffc75f", "#f07d2f", "#b53d2f"])
    im = ax.imshow(values, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
    ax.set_xticks(np.arange(len(PG)))
    ax.set_xticklabels(PG, fontsize=9, weight="bold")
    for tick, gene in zip(ax.get_xticklabels(), PG):
        tick.set_color(COLORS[gene])
    ax.set_yticks(np.arange(len(ordered)))
    ax.set_yticklabels(ordered, fontsize=7.4)
    ax.tick_params(length=0)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            if values[i, j] > 0:
                ax.text(j, i, f"{values[i, j]:.0f}", ha="center", va="center", fontsize=6.4, color="#3b2d1f")
    panel_title(ax, "E. Top perturbation signature")
    ax.set_xlabel("Pseudo-knockout target", fontsize=8.5)
    cbar = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.015)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("FC-like perturbation", fontsize=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_facecolor(BG)


def plot_enrichment(ax, gene: str, enrich: pd.DataFrame, label: str) -> None:
    color = COLORS.get(gene, "#777777")
    if enrich.empty:
        ax.axis("off")
        panel_title(ax, f"{label}. {gene} enrichment")
        ax.text(0.5, 0.5, "No enriched terms", ha="center", va="center", fontsize=9)
        return
    plot_df = enrich.iloc[::-1].copy()
    colors = [color if src == "KEGG" else "#f4c74d" for src in plot_df["source"]]
    y = np.arange(len(plot_df))
    ax.barh(y, plot_df["score"], color=colors, edgecolor="white", linewidth=0.5)
    labels = [wrap(f"{d} ({s})", 28) for d, s in zip(plot_df["Description"], plot_df["source"])]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6.7)
    ax.set_xlabel("-log10(FDR)", fontsize=8)
    panel_title(ax, f"{label}. {gene} top pathways")
    style_ax(ax, grid=True)


def plot_geneformer_bar(ax) -> pd.DataFrame:
    gf = pd.read_csv(DATA / "block29_geneformer_perturbation.tsv", sep="\t")
    gf = gf[gf["gene"].isin(PG)].copy()
    gf["gene"] = pd.Categorical(gf["gene"], categories=PG, ordered=True)
    gf = gf.sort_values("gene")
    n_cells = 300
    if (DATA / "block29_geneformer_percell_summary.tsv").exists():
      try:
        percell_summary = pd.read_csv(DATA / "block29_geneformer_percell_summary.tsv", sep="\t")
        if "n_cells" in percell_summary.columns and len(percell_summary):
            n_cells = int(pd.to_numeric(percell_summary["n_cells"], errors="coerce").dropna().median())
      except Exception:
        pass
    yerr = gf.get("std_cosine_dist", pd.Series(np.zeros(len(gf)))) / np.sqrt(max(n_cells, 1))
    x = np.arange(len(gf))
    ax.bar(
        x,
        gf["mean_cosine_dist"],
        yerr=yerr,
        color=[COLORS[g] for g in gf["gene"].astype(str)],
        edgecolor="white",
        linewidth=0.8,
        capsize=3,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(gf["gene"], fontsize=9, weight="bold")
    for tick, gene in zip(ax.get_xticklabels(), gf["gene"].astype(str)):
        tick.set_color(COLORS[gene])
    ax.set_ylabel("Mean embedding shift\n(1 - cosine similarity)", fontsize=8.5)
    panel_title(ax, "G. Geneformer virtual KD")
    ymax = float((gf["mean_cosine_dist"] + yerr).max()) * 1.35
    ax.set_ylim(0, ymax if ymax > 0 else 1)
    style_ax(ax)
    return gf


def plot_functional_heatmap(ax) -> None:
    fs = pd.read_csv(DATA / "block29_geneformer_functional_state.tsv", sep="\t")
    fs = fs[(fs["gene"].isin(PG)) & (fs["stratify_by"] == "celltype")].copy()
    pivot = fs.pivot_table(index="group", columns="gene", values="mean_cosine_dist", aggfunc="mean")
    pivot = pivot[[g for g in PG if g in pivot.columns]]
    pivot = pivot.loc[pivot.mean(axis=1).sort_values(ascending=False).index]
    values = pivot.to_numpy(float)
    vmax = np.nanpercentile(values, 95) if np.isfinite(values).any() else 1
    cmap = LinearSegmentedColormap.from_list("blue_magenta", ["#eff6ff", "#84b7e8", "#7e52a0", "#c6426e"])
    im = ax.imshow(values, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
    ax.set_xticks(np.arange(pivot.shape[1]))
    ax.set_xticklabels(pivot.columns, fontsize=9, weight="bold")
    for tick, gene in zip(ax.get_xticklabels(), pivot.columns):
        tick.set_color(COLORS[gene])
    ax.set_yticks(np.arange(pivot.shape[0]))
    ax.set_yticklabels(pivot.index, fontsize=8)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            ax.text(j, i, f"{values[i, j]:.4f}", ha="center", va="center", fontsize=6.4, color="#111111")
    panel_title(ax, "H. Cell-state sensitivity")
    cbar = plt.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
    cbar.ax.tick_params(labelsize=7)
    cbar.set_label("Mean shift", fontsize=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_facecolor(BG)


def plot_rank_shift(ax, gene: str, label: str) -> None:
    path = DATA / f"block29_geneformer_ranking_change_{gene}.tsv"
    if not path.exists():
        ax.axis("off")
        return
    df = pd.read_csv(path, sep="\t").head(18).copy()
    for col in [
        "rank_position",
        "kd_rank_position",
        "mean_rank_shift",
        "mean_abs_rank_shift",
        "affected_cell_fraction",
        "detected_fraction",
    ]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    if "mean_rank_shift" not in df or df["mean_rank_shift"].isna().all():
        df["mean_rank_shift"] = df["rank_position"] - df["kd_rank_position"]
    if "affected_cell_fraction" not in df or df["affected_cell_fraction"].isna().all():
        df["affected_cell_fraction"] = (df["mean_rank_shift"].abs() > 0).astype(float)
    if "mean_abs_rank_shift" not in df or df["mean_abs_rank_shift"].isna().all():
        df["mean_abs_rank_shift"] = df["mean_rank_shift"].abs()
    color = COLORS.get(gene, "#777777")
    df = df.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(df))
    size = 7 + 45 * (df["affected_cell_fraction"] / max(df["affected_cell_fraction"].max(), 1e-12))
    ax.hlines(y, 0, df["mean_rank_shift"], color="#d4d7db", linewidth=1.0, zorder=1)
    ax.scatter(
        df["mean_rank_shift"],
        y,
        s=size,
        color=color,
        alpha=0.70,
        edgecolors="white",
        linewidths=0.25,
        zorder=3,
    )
    ax.axvline(0, color="#555555", linestyle="--", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(df["gene"], fontsize=6.7)
    panel_title(ax, f"{label}. {gene} rank shift")
    ax.set_xlabel("Mean original rank - KD rank", fontsize=8)
    ax.set_ylabel("")
    xmax = max(float(df["mean_rank_shift"].max()) * 1.12, 0.01)
    xmin = min(float(df["mean_rank_shift"].min()) * 1.12, -0.005)
    ax.set_xlim(xmin, xmax)
    style_ax(ax)


def main() -> None:
    for path in FIG.glob("Block29_panel_*"):
        if path.is_file():
            path.unlink()
    refresh_expression_rank_shift_tables()
    refresh_geneformer_percell_summary()
    sct = {gene: read_sct(gene) for gene in PG}

    fig = plt.figure(figsize=(24, 17), facecolor="#f3f4f6")
    outer = gridspec.GridSpec(
        3,
        1,
        height_ratios=[1.02, 1.04, 1.02],
        hspace=0.25,
        top=0.92,
        bottom=0.045,
        left=0.035,
        right=0.985,
    )

    fig.text(
        0.035,
        0.975,
        "Block29 virtual perturbation spectrum in cells",
        fontsize=23,
        weight="bold",
        color=TEXT,
        ha="left",
        va="top",
    )
    fig.text(
        0.035,
        0.948,
        "Real-data rendering of scTenifoldKnk pseudo-knockout, top10 perturbation enrichment, and Geneformer expression-zeroing virtual KD.",
        fontsize=10.5,
        color="#555555",
        ha="left",
        va="top",
    )

    gs0 = outer[0].subgridspec(1, 4, wspace=0.24)
    for i, gene in enumerate(PG):
        ax = fig.add_subplot(gs0[0, i])
        plot_volcano(ax, gene, sct[gene], chr(ord("A") + i))

    gs1 = outer[1].subgridspec(1, 3, width_ratios=[1.15, 1, 1], wspace=0.34)
    ax_heat = fig.add_subplot(gs1[0, 0])
    plot_top_heatmap(ax_heat, sct)
    gs_enrich = gs1[0, 1:].subgridspec(2, 2, wspace=0.55, hspace=0.42)
    for i, gene in enumerate(PG):
        ax = fig.add_subplot(gs_enrich[i // 2, i % 2])
        plot_enrichment(ax, gene, read_enrich(gene), f"F{i+1}")

    gs2 = outer[2].subgridspec(1, 4, width_ratios=[0.95, 1.15, 1, 1], wspace=0.34)
    ax_gf = fig.add_subplot(gs2[0, 0])
    plot_geneformer_bar(ax_gf)
    ax_state = fig.add_subplot(gs2[0, 1])
    plot_functional_heatmap(ax_state)
    gs_rank = gs2[0, 2:].subgridspec(2, 2, wspace=0.35, hspace=0.42)
    for i, gene in enumerate(PG):
        ax = fig.add_subplot(gs_rank[i // 2, i % 2])
        plot_rank_shift(ax, gene, f"I{i+1}")

    fig.savefig(FIG / "Block29_master_figure.png", dpi=360, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(FIG / "Block29_master_figure.pdf", bbox_inches="tight", facecolor=fig.get_facecolor())
    shutil.copy2(FIG / "Block29_master_figure.png", FIG / "Block29_master_clean.png")
    shutil.copy2(FIG / "Block29_master_figure.pdf", FIG / "Block29_master_clean.pdf")
    plt.close(fig)

    panel_files: list[str] = []

    def save_panel(basename: str, plotter, figsize: tuple[float, float] = (6.4, 4.8)) -> None:
        fig_panel, ax_panel = plt.subplots(figsize=figsize, facecolor=BG)
        plotter(ax_panel)
        fig_panel.tight_layout()
        fig_panel.savefig(FIG / f"{basename}.png", dpi=420, bbox_inches="tight", facecolor=fig_panel.get_facecolor())
        fig_panel.savefig(FIG / f"{basename}.pdf", bbox_inches="tight", facecolor=fig_panel.get_facecolor())
        plt.close(fig_panel)
        panel_files.append(f"{basename}.png/.pdf")

    for i, gene in enumerate(PG):
        save_panel(
            f"Block29_panel_{chr(ord('A') + i)}_{gene}_scTenifoldKnk_volcano",
            lambda ax, g=gene, lab=chr(ord("A") + i): plot_volcano(ax, g, sct[g], lab),
            (5.7, 4.4),
        )
    save_panel("Block29_panel_E_top_perturbation_signature", lambda ax: plot_top_heatmap(ax, sct), (7.0, 6.5))
    for i, gene in enumerate(PG):
        save_panel(
            f"Block29_panel_F{i + 1}_{gene}_top10_GO_KEGG_enrichment",
            lambda ax, g=gene, lab=f"F{i + 1}": plot_enrichment(ax, g, read_enrich(g), lab),
            (7.4, 4.6),
        )
    save_panel("Block29_panel_G_geneformer_virtual_KD", plot_geneformer_bar, (5.6, 4.7))
    save_panel("Block29_panel_H_cell_state_sensitivity", plot_functional_heatmap, (6.6, 5.2))
    for i, gene in enumerate(PG):
        save_panel(
            f"Block29_panel_I{i + 1}_{gene}_geneformer_rank_shift",
            lambda ax, g=gene, lab=f"I{i + 1}": plot_rank_shift(ax, g, lab),
            (6.4, 4.7),
        )

    with (BD / "summary_figure.txt").open("w", encoding="utf-8") as handle:
        handle.write("figure\tBlock29_master_figure.png/pdf\n")
        handle.write("source_tables\tscTenifoldKnk full perturbation lists; clusterProfiler GO/KEGG; Geneformer KD tables\n")
        handle.write("final_prognostic_genes\t" + ",".join(PG) + "\n")
        handle.write("individual_panels\t" + ",".join(panel_files) + "\n")
        handle.write("rank_shift_method\tRecomputed from real expression ranks across all Block29 cells after target expression zeroing; old first-cell token-position proxy replaced.\n")
        handle.write("style\tMulti-panel summary of perturbation and enrichment results\n")

    summary_path = BD / "summary.txt"
    if summary_path.exists():
        lines = summary_path.read_text(encoding="utf-8").splitlines()
        lines = [line for line in lines if not line.startswith("individual_panels\t")]
        lines.append("individual_panels\t" + ",".join(panel_files))
        summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    src = Path(__file__).resolve()
    dst = (BD / "code" / "plot_block29_summary.py").resolve()
    if src != dst:
        shutil.copy2(src, dst)


if __name__ == "__main__":
    main()
