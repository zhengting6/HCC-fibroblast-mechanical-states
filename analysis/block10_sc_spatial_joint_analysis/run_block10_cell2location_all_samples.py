#!/usr/bin/env python3
"""Block10: map scRNA-defined cell states to 12 HRA000437 Visium samples with cell2location."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path


def find_project_root() -> Path:
    starts = [os.environ.get("LIHC_PROJECT_ROOT", ""), str(Path(__file__).resolve()), str(Path.cwd())]
    for start in [s for s in starts if s]:
        cur = Path(start).expanduser().resolve()
        if cur.is_file():
            cur = cur.parent
        while True:
            if (cur / "analysis").is_dir() and (cur / "data").is_dir():
                return cur
            if cur.parent == cur:
                break
            cur = cur.parent
    raise RuntimeError("Cannot locate project root.")


ROOT = find_project_root()
ENV_CANDIDATES = []
if os.environ.get("BLOCK10_CELL2LOCATION_PYTHON", "").strip():
    ENV_CANDIDATES.append(Path(os.environ["BLOCK10_CELL2LOCATION_PYTHON"]))
ENV_CANDIDATES.extend(
    [
        ROOT / ".envs" / "cell2location" / "bin" / "python",
        Path("envs/cell2location/bin/python"),
        Path("envs/cell2loc_env311/bin/python"),
    ]
)
ENV_PYTHON = next((p for p in ENV_CANDIDATES if p.is_file()), None)
if ENV_PYTHON is not None and Path(sys.executable).resolve() != ENV_PYTHON.resolve() and os.environ.get("BLOCK10_NO_REEXEC") != "1":
    os.execv(str(ENV_PYTHON), [str(ENV_PYTHON), str(Path(__file__).resolve()), *sys.argv[1:]])


import warnings

warnings.filterwarnings("ignore", category=FutureWarning)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from cell2location.models import Cell2location
from scipy.spatial import cKDTree
from scipy.stats import kruskal, mannwhitneyu


BLOCK_DIR = ROOT / "results" / "block10_sc_spatial_joint_analysis"
DATA_DIR = BLOCK_DIR / "data"
RUN_NAME = os.environ.get("BLOCK10_RUN_NAME", "cell2location_current_block04_12sample_v1")
RESULTS_DIR = BLOCK_DIR / "results" / RUN_NAME
FIGURES_DIR = BLOCK_DIR / "figures" / RUN_NAME
MODEL_DIR = RESULTS_DIR / "models"

MANIFEST_PATH = ROOT / "results" / "block09_spatial_qc_clustering" / "data" / "manifest_used.tsv"
SPATIAL_DIR = ROOT / "data" / "spatial_hcc_hra000437" / "processed"
BLOCK09_RESULTS = ROOT / "results" / "block09_spatial_qc_clustering" / "results"
REFERENCE_PATH = DATA_DIR / "block10_reference_mean_counts.tsv"
REFERENCE_PREP_SCRIPT = BLOCK_DIR / "code" / "run_block10_prepare_reference.R"

CLASS_ORDER = [
    "Hepatocyte",
    "Endothelial",
    "Myeloid",
    "T/NK",
    "B",
    "Fibroblast_LMS",
    "Fibroblast_MMS",
    "Fibroblast_HMS",
]
KEY_STATES = ["Fibroblast_HMS", "Fibroblast_MMS", "Fibroblast_LMS"]

MAX_EPOCHS = int(os.environ.get("BLOCK10_MAX_EPOCHS", "300"))
POSTERIOR_SAMPLES = int(os.environ.get("BLOCK10_POSTERIOR_SAMPLES", "300"))
N_CELLS_PER_LOCATION = int(os.environ.get("BLOCK10_N_CELLS_PER_LOCATION", "30"))
DETECTION_ALPHA = int(os.environ.get("BLOCK10_DETECTION_ALPHA", "20"))
NICHE_K = int(os.environ.get("BLOCK10_NICHE_K", "20"))
OVERWRITE = os.environ.get("BLOCK10_OVERWRITE", "0") == "1"
REPLOT = os.environ.get("BLOCK10_REPLOT", "0") == "1"
RANDOM_SEED = int(os.environ.get("BLOCK10_RANDOM_SEED", "20260508"))


def p_to_stars(p_value: float) -> str:
    if not np.isfinite(p_value):
        return "ns"
    if p_value < 1e-4:
        return "****"
    if p_value < 1e-3:
        return "***"
    if p_value < 1e-2:
        return "**"
    if p_value < 0.05:
        return "*"
    return "ns"


def ensure_dirs() -> None:
    for path in [DATA_DIR, RESULTS_DIR, FIGURES_DIR, MODEL_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def ensure_reference() -> None:
    if REFERENCE_PATH.exists() and os.environ.get("BLOCK10_REBUILD_REFERENCE", "0") != "1":
        return
    if not REFERENCE_PREP_SCRIPT.exists():
        raise FileNotFoundError(f"Missing reference prep script: {REFERENCE_PREP_SCRIPT}")
    print("Reference profile missing; running Block10 reference preparation with Rscript.")
    subprocess.run(["Rscript", str(REFERENCE_PREP_SCRIPT)], cwd=str(BLOCK_DIR / "code"), check=True)
    if not REFERENCE_PATH.exists():
        raise FileNotFoundError(f"Reference prep did not create: {REFERENCE_PATH}")


def requested_samples(manifest: pd.DataFrame) -> list[str]:
    sample_env = os.environ.get("BLOCK10_SAMPLES", "").strip()
    if not sample_env:
        return manifest["sample"].tolist()
    requested = [s.strip() for s in sample_env.split(",") if s.strip()]
    missing = sorted(set(requested) - set(manifest["sample"]))
    if missing:
        raise ValueError(f"Requested samples not in manifest: {missing}")
    return requested


def load_reference() -> pd.DataFrame:
    ref = pd.read_csv(REFERENCE_PATH, sep="\t")
    ref = ref.set_index("gene")
    keep_cols = [c for c in CLASS_ORDER if c in ref.columns]
    if len(keep_cols) < 3:
        raise ValueError(f"Reference profile has too few classes: {ref.columns.tolist()}")
    ref = ref.loc[:, keep_cols].copy()
    ref = ref.loc[ref.sum(axis=1) > 0]
    ref[ref < 0] = 0
    return ref


def load_visium(sample: str, row: pd.Series, ref: pd.DataFrame) -> tuple[sc.AnnData, pd.DataFrame]:
    sample_dir = SPATIAL_DIR / sample
    if not sample_dir.exists():
        raise FileNotFoundError(f"Missing Visium sample directory: {sample_dir}")
    qc_path = BLOCK09_RESULTS / sample / "qc_metrics_after_filter.tsv"
    if not qc_path.exists():
        raise FileNotFoundError(f"Missing Block09 QC output for {sample}: {qc_path}")

    qc = pd.read_csv(qc_path, sep="\t")
    adata = sc.read_visium(str(sample_dir), count_file="filtered_feature_bc_matrix.h5")
    adata.var_names_make_unique()
    qc_spots = qc["spot_id"].astype(str).tolist()
    adata = adata[[spot for spot in qc_spots if spot in adata.obs_names], :].copy()
    if adata.n_obs < 50:
        raise ValueError(f"Too few QC Visium spots for {sample}: {adata.n_obs}")
    adata.layers["counts"] = adata.X.copy()
    adata.obs["sample"] = sample
    adata.obs["patient"] = str(row["patient"])
    adata.obs["site_code"] = str(row["site_code"])
    adata.obs["site"] = str(row["site"])

    shared_genes = adata.var_names.intersection(ref.index)
    if len(shared_genes) < 500:
        raise ValueError(f"Too few shared genes for {sample}: {len(shared_genes)}")
    adata = adata[:, shared_genes].copy()
    adata.X = adata.layers["counts"][:, adata.var_names.isin(shared_genes)].copy()
    ref_sample = ref.loc[shared_genes].copy()
    return adata, ref_sample


def run_cell2location(sample: str, adata: sc.AnnData, cell_state_df: pd.DataFrame) -> sc.AnnData:
    print(f"{sample}: setting up cell2location with {adata.n_obs} spots and {adata.n_vars} genes")
    Cell2location.setup_anndata(adata=adata)
    mod = Cell2location(
        adata,
        cell_state_df=cell_state_df,
        N_cells_per_location=N_CELLS_PER_LOCATION,
        detection_alpha=DETECTION_ALPHA,
    )
    print(f"{sample}: training cell2location for {MAX_EPOCHS} epochs on CPU")
    mod.train(max_epochs=MAX_EPOCHS, batch_size=None, train_size=1, accelerator="cpu")
    print(f"{sample}: exporting posterior with {POSTERIOR_SAMPLES} samples")
    adata = mod.export_posterior(
        adata,
        sample_kwargs={"num_samples": POSTERIOR_SAMPLES, "batch_size": adata.n_obs},
    )
    sample_model_dir = MODEL_DIR / sample
    mod.save(str(sample_model_dir), overwrite=True)
    return adata


def extract_abundance(sample: str, adata: sc.AnnData, fallback_classes: list[str]) -> pd.DataFrame:
    abund_key = None
    for key in ["q05_cell_abundance_w_sf", "means_cell_abundance_w_sf", "q95_cell_abundance_w_sf"]:
        if key in adata.obsm:
            abund_key = key
            break
    if abund_key is None:
        raise KeyError(f"{sample}: no cell2location abundance matrix found. obsm keys: {list(adata.obsm.keys())}")

    abundance = adata.obsm[abund_key]
    if isinstance(abundance, pd.DataFrame):
        abundance_df = abundance.copy()
    else:
        factor_names = adata.uns.get("mod", {}).get("factor_names", None)
        if factor_names is None or len(factor_names) != abundance.shape[1]:
            factor_names = fallback_classes
        abundance_df = pd.DataFrame(np.asarray(abundance), index=adata.obs_names, columns=factor_names)

    rename_map = {}
    for col in abundance_df.columns:
        clean = str(col)
        for prefix in [
            "q05cell_abundance_w_sf_",
            "means_cell_abundance_w_sf_",
            "q95cell_abundance_w_sf_",
            "q05_cell_abundance_w_sf_",
            "means_cell_abundance_w_sf_",
            "q95_cell_abundance_w_sf_",
        ]:
            if clean.startswith(prefix):
                clean = clean.replace(prefix, "")
        rename_map[col] = clean
    abundance_df = abundance_df.rename(columns=rename_map)

    coords = pd.DataFrame(adata.obsm["spatial"], index=adata.obs_names, columns=["spatial_x", "spatial_y"])
    out = abundance_df.copy()
    out.insert(0, "spot_id", adata.obs_names)
    out.insert(1, "sample", sample)
    out.insert(2, "patient", adata.obs["patient"].iloc[0])
    out.insert(3, "site_code", adata.obs["site_code"].iloc[0])
    out.insert(4, "site", adata.obs["site"].iloc[0])
    out = out.merge(coords, left_on="spot_id", right_index=True, how="left")
    return out


def build_niche_abundance(spot_abund: pd.DataFrame, k: int = NICHE_K) -> pd.DataFrame:
    key_cols = [c for c in KEY_STATES if c in spot_abund.columns]
    if not key_cols:
        raise ValueError(f"Key fibroblast states absent from abundance table: {spot_abund.columns.tolist()}")
    coords = spot_abund[["spatial_x", "spatial_y"]].to_numpy()
    _, indices = cKDTree(coords).query(coords, k=min(k, len(coords)))
    if indices.ndim == 1:
        indices = indices[:, None]
    rows = []
    for i, neigh_idx in enumerate(indices):
        sub = spot_abund.iloc[neigh_idx]
        base = spot_abund.iloc[i]
        for state_col in key_cols:
            rows.append(
                {
                    "sample": base["sample"],
                    "patient": base["patient"],
                    "site_code": base["site_code"],
                    "site": base["site"],
                    "spot_id": base["spot_id"],
                    "spatial_x": base["spatial_x"],
                    "spatial_y": base["spatial_y"],
                    "state": state_col.replace("Fibroblast_", ""),
                    "niche_median_abundance": float(sub[state_col].median()),
                    "niche_mean_abundance": float(sub[state_col].mean()),
                    "n_neighbors": int(len(neigh_idx)),
                }
            )
    return pd.DataFrame(rows)


def make_stats(niche_df: pd.DataFrame) -> pd.DataFrame:
    states = [s for s in ["HMS", "MMS", "LMS"] if s in niche_df["state"].unique()]
    rows = []
    if len(states) >= 2:
        groups = [niche_df.loc[niche_df["state"] == s, "niche_median_abundance"].to_numpy() for s in states]
        stat, p_value = kruskal(*groups)
        rows.append({"comparison": "Kruskal-Wallis", "group1": "all", "group2": "all", "statistic": stat, "p_value": p_value})
    for i, s1 in enumerate(states):
        for s2 in states[(i + 1) :]:
            x = niche_df.loc[niche_df["state"] == s1, "niche_median_abundance"].to_numpy()
            y = niche_df.loc[niche_df["state"] == s2, "niche_median_abundance"].to_numpy()
            stat, p_value = mannwhitneyu(x, y, alternative="two-sided")
            rows.append({"comparison": "Mann-Whitney U", "group1": s1, "group2": s2, "statistic": stat, "p_value": p_value})
    return pd.DataFrame(rows)


STATE_PALETTE = {"HMS": "#cf6b6d", "MMS": "#9a83bd", "LMS": "#5b7fa6"}
STATE_CMAP = {
    "Fibroblast_HMS": "Reds",
    "Fibroblast_MMS": "Purples",
    "Fibroblast_LMS": "Blues",
}


def plot_spatial_panel(
    ax: plt.Axes,
    spot_abund: pd.DataFrame,
    col: str,
    title: str,
    cmap: str,
    *,
    colorbar: bool = True,
    point_size: float = 10,
) -> None:
    values = spot_abund[col].astype(float).to_numpy()
    vmin, vmax = np.nanpercentile(values, [2, 98])
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
        vmin, vmax = np.nanmin(values), np.nanmax(values)
    ax.scatter(spot_abund["spatial_x"], -spot_abund["spatial_y"], c="#edf0f2", s=point_size, linewidths=0, alpha=0.9)
    scp = ax.scatter(
        spot_abund["spatial_x"],
        -spot_abund["spatial_y"],
        c=values,
        s=point_size * 1.25,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        linewidths=0,
        alpha=0.96,
    )
    ax.set_title(title, fontsize=9.5, fontweight="bold", pad=4)
    ax.set_aspect("equal")
    ax.axis("off")
    if colorbar:
        cbar = plt.colorbar(scp, ax=ax, fraction=0.046, pad=0.02)
        cbar.ax.tick_params(labelsize=7, length=2)


def make_sample_figure(sample: str, spot_abund: pd.DataFrame, niche_df: pd.DataFrame, stats_df: pd.DataFrame) -> None:
    class_cols = [c for c in CLASS_ORDER if c in spot_abund.columns]
    sns.set_theme(style="white", context="paper")
    fig = plt.figure(figsize=(13.2, 8.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[0.96, 1.05], wspace=0.1, hspace=0.16)

    ax1 = fig.add_subplot(gs[0, 0])
    mean_df = spot_abund[class_cols].mean().sort_values(ascending=True).reset_index()
    mean_df.columns = ["reference_class", "mean_abundance"]
    y_pos = np.arange(mean_df.shape[0])
    dot_colors = [
        STATE_PALETTE.get(str(name).replace("Fibroblast_", ""), "#7da1b7")
        for name in mean_df["reference_class"]
    ]
    ax1.hlines(y_pos, 0, mean_df["mean_abundance"], color="#cfd8df", linewidth=2.2, zorder=1)
    ax1.scatter(mean_df["mean_abundance"], y_pos, s=48, color=dot_colors, edgecolor="white", linewidth=0.6, zorder=2)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(mean_df["reference_class"])
    ax1.set_title("A. Mean cell2location abundance", fontweight="bold", fontsize=10.5, loc="left")
    ax1.set_xlabel("Mean abundance")
    ax1.set_ylabel("")
    ax1.tick_params(axis="y", labelsize=8)
    ax1.grid(axis="x", color="#e6e6e6", linewidth=0.8)

    ax2 = fig.add_subplot(gs[0, 1])
    state_mean = (
        spot_abund[["Fibroblast_HMS", "Fibroblast_MMS", "Fibroblast_LMS"]]
        .mean()
        .rename(index={"Fibroblast_HMS": "HMS", "Fibroblast_MMS": "MMS", "Fibroblast_LMS": "LMS"})
        .reset_index()
    )
    state_mean.columns = ["state", "mean_abundance"]
    state_order = ["HMS", "MMS", "LMS"]
    state_mean["state"] = pd.Categorical(state_mean["state"], categories=state_order, ordered=True)
    state_mean = state_mean.sort_values("state")
    x_pos = np.arange(state_mean.shape[0])
    ax2.plot(x_pos, state_mean["mean_abundance"], color="#aab4bf", linewidth=1.8, zorder=1)
    ax2.scatter(
        x_pos,
        state_mean["mean_abundance"],
        s=110,
        color=[STATE_PALETTE[s] for s in state_mean["state"].astype(str)],
        edgecolor="white",
        linewidth=0.8,
        zorder=2,
    )
    for x_i, value in zip(x_pos, state_mean["mean_abundance"]):
        ax2.text(x_i, value + 0.04, f"{value:.2f}", ha="center", va="bottom", fontsize=8)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(state_mean["state"].astype(str))
    ax2.set_title("B. Fibroblast state abundance", fontweight="bold", fontsize=10.5, loc="left")
    ax2.set_xlabel("")
    ax2.set_ylabel("Mean abundance")
    ax2.grid(axis="y", color="#e6e6e6", linewidth=0.8)

    ax3 = fig.add_subplot(gs[0, 2])
    plot_spatial_panel(ax3, spot_abund, "Fibroblast_HMS", "C. HMS spatial map", "Reds", point_size=8)
    ax4 = fig.add_subplot(gs[1, 0])
    plot_spatial_panel(ax4, spot_abund, "Fibroblast_MMS", "D. MMS spatial map", "Purples", point_size=8)
    ax5 = fig.add_subplot(gs[1, 1])
    plot_spatial_panel(ax5, spot_abund, "Fibroblast_LMS", "E. LMS spatial map", "Blues", point_size=8)

    ax6 = fig.add_subplot(gs[1, 2])
    order = [s for s in ["HMS", "MMS", "LMS"] if s in niche_df["state"].unique()]
    sns.boxplot(
        data=niche_df,
        x="state",
        y="niche_median_abundance",
        order=order,
        hue="state",
        palette=STATE_PALETTE,
        legend=False,
        ax=ax6,
        fliersize=1.2,
        linewidth=1,
    )
    ax6.set_title("F. Niche-level fibroblast states", fontweight="bold", fontsize=10.5, loc="left")
    ax6.set_xlabel("")
    ax6.set_ylabel("Niche median abundance")
    ax6.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    kw = stats_df.loc[stats_df["comparison"] == "Kruskal-Wallis"]
    if not kw.empty:
        p_value = float(kw["p_value"].iloc[0])
        ax6.text(
            0.5,
            0.97,
            p_to_stars(p_value),
            ha="center",
            va="top",
            transform=ax6.transAxes,
            fontsize=10.0,
            fontweight="bold",
        )

    sns.despine(fig=fig)
    fig.suptitle(f"Block10. cell2location spatial mapping: {sample}", fontsize=14, fontweight="bold")
    fig.savefig(FIGURES_DIR / f"{sample}_cell2location_spatial_mapping.png", dpi=260, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / f"{sample}_cell2location_spatial_mapping.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def sample_summary(spot_abund: pd.DataFrame, stats_df: pd.DataFrame) -> dict[str, object]:
    class_cols = [c for c in CLASS_ORDER if c in spot_abund.columns]
    means = spot_abund[class_cols].mean()
    key_means = {state: float(spot_abund[state].mean()) for state in KEY_STATES if state in spot_abund.columns}
    kw = stats_df.loc[stats_df["comparison"] == "Kruskal-Wallis"]
    row = {
        "sample": spot_abund["sample"].iloc[0],
        "patient": spot_abund["patient"].iloc[0],
        "site_code": spot_abund["site_code"].iloc[0],
        "site": spot_abund["site"].iloc[0],
        "spots": int(len(spot_abund)),
        "top_reference_class": str(means.idxmax()),
        "top_reference_mean_abundance": float(means.max()),
        "hms_mean_abundance": key_means.get("Fibroblast_HMS", np.nan),
        "mms_mean_abundance": key_means.get("Fibroblast_MMS", np.nan),
        "lms_mean_abundance": key_means.get("Fibroblast_LMS", np.nan),
        "hms_minus_lms_mean_abundance": key_means.get("Fibroblast_HMS", np.nan) - key_means.get("Fibroblast_LMS", np.nan),
        "kruskal_p_value": float(kw["p_value"].iloc[0]) if not kw.empty else np.nan,
        "max_epochs": MAX_EPOCHS,
        "posterior_samples": POSTERIOR_SAMPLES,
    }
    return row


def make_combined_figure(summary_df: pd.DataFrame, combined_spot: pd.DataFrame) -> None:
    long = summary_df.melt(
        id_vars=["sample", "patient", "site_code", "site"],
        value_vars=["hms_mean_abundance", "mms_mean_abundance", "lms_mean_abundance"],
        var_name="state",
        value_name="mean_abundance",
    )
    long["state"] = long["state"].map(
        {
            "hms_mean_abundance": "HMS",
            "mms_mean_abundance": "MMS",
            "lms_mean_abundance": "LMS",
        }
    )
    sns.set_theme(style="whitegrid", context="paper")
    fig = plt.figure(figsize=(15.4, 12.4), constrained_layout=True)
    gs = fig.add_gridspec(4, 3, height_ratios=[1.05, 1, 1, 1], hspace=0.08, wspace=0.08)
    ax_a = fig.add_subplot(gs[0, :2])
    ax_b = fig.add_subplot(gs[0, 2])

    state_order = ["HMS", "MMS", "LMS"]
    sample_order = summary_df["sample"].tolist()
    heat = (
        long.pivot(index="sample", columns="state", values="mean_abundance")
        .reindex(index=sample_order, columns=state_order)
    )
    site_labels = summary_df.set_index("sample").reindex(sample_order)["site_code"].astype(str)
    y_labels = [f"{sample}  {site}" for sample, site in zip(sample_order, site_labels)]
    sns.heatmap(
        heat,
        ax=ax_a,
        cmap=sns.light_palette("#b7525d", as_cmap=True),
        annot=True,
        fmt=".2f",
        linewidths=1.4,
        linecolor="white",
        cbar_kws={"label": "Mean cell2location abundance", "shrink": 0.78},
    )
    ax_a.set_title("A. Mechanical-state abundance matrix across 12 HRA000437 samples", fontweight="bold", loc="left")
    ax_a.set_xlabel("")
    ax_a.set_ylabel("")
    ax_a.set_yticklabels(y_labels, rotation=0, fontsize=8)
    ax_a.tick_params(axis="x", rotation=0, labelsize=9)

    site_order = [s for s in ["AdjacentNormal", "Tumor", "L"] if s in long["site"].unique()]
    sns.stripplot(
        data=long,
        x="site",
        y="mean_abundance",
        hue="state",
        order=site_order,
        hue_order=state_order,
        dodge=True,
        palette=STATE_PALETTE,
        ax=ax_b,
        size=4,
        alpha=0.74,
        linewidth=0.3,
        edgecolor="white",
        legend=False,
    )
    med = long.groupby(["site", "state"], as_index=False)["mean_abundance"].median()
    for state in state_order:
        sub = med.loc[med["state"] == state].set_index("site").reindex(site_order).reset_index()
        ax_b.plot(
            np.arange(len(site_order)),
            sub["mean_abundance"],
            color=STATE_PALETTE[state],
            linewidth=1.7,
            marker="D",
            markersize=4,
            label=state,
            zorder=3,
        )
    ax_b.legend(title="", frameon=True, fontsize=8, loc="upper right")
    ax_b.set_title("B. Site-level state shifts", fontweight="bold", loc="left")
    ax_b.set_xlabel("")
    ax_b.set_ylabel("Mean abundance")
    ax_b.tick_params(axis="x", rotation=18, labelsize=8)
    ax_b.grid(axis="y", color="#e6e6e6", linewidth=0.8)

    representative = []
    for site_code in ["N", "T", "L"]:
        candidates = summary_df.loc[summary_df["site_code"] == site_code].copy()
        if candidates.empty:
            continue
        if site_code == "T":
            chosen = candidates.sort_values("hms_mean_abundance", ascending=False)["sample"].iloc[0]
        else:
            chosen = candidates.sort_values("sample")["sample"].iloc[0]
        representative.append(chosen)
    representative = representative[:3]
    if len(representative) < 3:
        representative = summary_df["sample"].head(3).tolist()

    panel_letters = list("CDEFGHIJK")
    letter_i = 0
    state_rows = [
        ("Fibroblast_HMS", "HMS", "Reds"),
        ("Fibroblast_MMS", "MMS", "Purples"),
        ("Fibroblast_LMS", "LMS", "Blues"),
    ]
    for row_i, (state_col, state_name, cmap) in enumerate(state_rows, start=1):
        for col_i, sample in enumerate(representative):
            ax = fig.add_subplot(gs[row_i, col_i])
            sub = combined_spot.loc[combined_spot["sample"] == sample]
            plot_spatial_panel(
                ax,
                sub,
                state_col,
                f"{panel_letters[letter_i]}. {sample} {state_name}",
                cmap,
                colorbar=False,
                point_size=6,
            )
            letter_i += 1

    fig.suptitle("Block10. cell2location maps of scRNA-defined fibroblast mechanical states", fontsize=14, fontweight="bold")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_12sample_summary.png", dpi=280, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_12sample_summary.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_master_figure.png", dpi=280, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_master_figure.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def build_manifest_from_spatial_dir() -> pd.DataFrame:
    rows = []
    for sample_dir in sorted(SPATIAL_DIR.glob("HCC-*")):
        if not sample_dir.is_dir():
            continue
        match = re.match(r"^HCC-([0-9]+)([LNT])$", sample_dir.name)
        if not match:
            continue
        patient = int(match.group(1))
        site_code = match.group(2)
        site = {"N": "AdjacentNormal", "T": "Tumor", "L": "L"}[site_code]
        rows.append(
            {
                "sample": sample_dir.name,
                "patient": patient,
                "site_code": site_code,
                "site": site,
                "source_dir": str(sample_dir),
            }
        )
    manifest = pd.DataFrame(rows)
    if manifest.shape[0] != 12:
        raise ValueError(f"Expected 12 HRA000437 spatial samples in {SPATIAL_DIR}; found {manifest.shape[0]}")
    return manifest


def load_manifest() -> pd.DataFrame:
    if MANIFEST_PATH.exists():
        manifest = pd.read_csv(MANIFEST_PATH, sep="\t")
    else:
        manifest = build_manifest_from_spatial_dir()
    required = {"sample", "patient", "site_code"}
    missing = required - set(manifest.columns)
    if missing:
        raise ValueError(f"Block10 manifest missing columns: {sorted(missing)}")
    manifest["site"] = manifest["site_code"].map({"N": "AdjacentNormal", "T": "Tumor", "L": "L"}).fillna(manifest.get("site", manifest["site_code"]))
    manifest = manifest.sort_values("sample").reset_index(drop=True)
    return manifest


def run_one_sample(sample: str, row: pd.Series, ref: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sample_dir = RESULTS_DIR / sample
    sample_dir.mkdir(parents=True, exist_ok=True)
    spot_path = sample_dir / f"{sample}_cell2location_spot_abundance.tsv"
    niche_path = sample_dir / f"{sample}_cell2location_niche_HMS_MMS_LMS_abundance.tsv"
    stats_path = sample_dir / f"{sample}_cell2location_HMS_MMS_LMS_statistics.tsv"
    if spot_path.exists() and niche_path.exists() and stats_path.exists() and not OVERWRITE:
        print(f"{sample}: existing output found; keeping it because BLOCK10_OVERWRITE is not 1")
        spot_abund = pd.read_csv(spot_path, sep="\t")
        niche_df = pd.read_csv(niche_path, sep="\t")
        stats_df = pd.read_csv(stats_path, sep="\t")
        if REPLOT:
            make_sample_figure(sample, spot_abund, niche_df, stats_df)
        return (spot_abund, niche_df, stats_df)

    adata, ref_sample = load_visium(sample, row, ref)
    adata = run_cell2location(sample, adata, ref_sample)
    spot_abund = extract_abundance(sample, adata, ref_sample.columns.tolist())
    niche_df = build_niche_abundance(spot_abund)
    stats_df = make_stats(niche_df)
    spot_abund.to_csv(spot_path, sep="\t", index=False)
    niche_df.to_csv(niche_path, sep="\t", index=False)
    stats_df.to_csv(stats_path, sep="\t", index=False)
    make_sample_figure(sample, spot_abund, niche_df, stats_df)
    return spot_abund, niche_df, stats_df


def write_readme(samples: list[str], summary_df: pd.DataFrame) -> None:
    readme = f"""# Block10 scRNA-spatial joint analysis

This block maps scRNA-defined cell classes and fibroblast mechanical states to real HRA000437 Visium spots using cell2location.

## Inputs

- scRNA reference signatures: `results/block10_sc_spatial_joint_analysis/data/block10_reference_mean_counts.tsv`
- Spatial inputs: `data/spatial_hcc_hra000437/processed/<sample>`
- Block09 QC spots: `results/block09_spatial_qc_clustering/results/<sample>/qc_metrics_after_filter.tsv`

## Method

- cell2location version: 0.1.5
- scRNA reference source: current Block01 cell types plus current Block04 fibroblast LMS/MMS/HMS states
- Samples processed: {", ".join(samples)}
- MAX_EPOCHS: {MAX_EPOCHS}
- POSTERIOR_SAMPLES: {POSTERIOR_SAMPLES}
- N_CELLS_PER_LOCATION: {N_CELLS_PER_LOCATION}
- DETECTION_ALPHA: {DETECTION_ALPHA}
- NICHE_K: {NICHE_K}

## Outputs

- `results/{RUN_NAME}/<sample>/<sample>_cell2location_spot_abundance.tsv`
- `results/{RUN_NAME}/<sample>/<sample>_cell2location_niche_HMS_MMS_LMS_abundance.tsv`
- `results/{RUN_NAME}/block10_cell2location_12sample_summary.tsv`
- `results/{RUN_NAME}/block10_HMS_MMS_LMS_abundance_by_sample.tsv`
- `results/{RUN_NAME}/block10_dominant_state_proportion_by_sample.tsv`
- `results/{RUN_NAME}/block10_dominant_state_call_by_sample.tsv`
- `figures/{RUN_NAME}/Block10_cell2location_12sample_summary.png`
- `figures/{RUN_NAME}/Block10_cell2location_master_figure.png`
- `figures/{RUN_NAME}/Block10_main_text_composite_figure.png`
- `figures/{RUN_NAME}/Block10_cell2location_abundance_dominance_summary.png`
- `figures/{RUN_NAME}/Block10_HMS_MMS_LMS_abundance_12section_quantification.png`
- `figures/{RUN_NAME}/Block10_dominant_state_proportion_12section.png`
- `figures/{RUN_NAME}/<sample>_cell2location_spatial_mapping.png`

## Quick summary

- Processed samples: {len(summary_df)}
- Total QC spots mapped: {int(summary_df["spots"].sum())}
"""
    (BLOCK_DIR / "README.md").write_text(readme)


def main() -> None:
    np.random.seed(RANDOM_SEED)
    ensure_dirs()
    ensure_reference()

    manifest = load_manifest()
    samples = requested_samples(manifest)
    manifest = manifest.loc[manifest["sample"].isin(samples)].copy()
    manifest = manifest.set_index("sample").loc[samples].reset_index()
    ref = load_reference()

    print("Block10 cell2location mapping")
    print(f"Project root: {ROOT}")
    print(f"Samples: {', '.join(samples)}")
    print(f"Reference genes/classes: {ref.shape[0]} genes x {ref.shape[1]} classes")

    spot_tables = []
    niche_tables = []
    stats_tables = []
    summary_rows = []
    for _, row in manifest.iterrows():
        sample = str(row["sample"])
        print(f"\n=== {sample} ===")
        spot_abund, niche_df, stats_df = run_one_sample(sample, row, ref)
        spot_tables.append(spot_abund)
        niche_tables.append(niche_df)
        stats_df = stats_df.copy()
        stats_df.insert(0, "sample", sample)
        stats_tables.append(stats_df)
        summary_rows.append(sample_summary(spot_abund, stats_df))

    combined_spot = pd.concat(spot_tables, ignore_index=True)
    combined_niche = pd.concat(niche_tables, ignore_index=True)
    combined_stats = pd.concat(stats_tables, ignore_index=True)
    summary_df = pd.DataFrame(summary_rows)

    combined_spot.to_csv(RESULTS_DIR / "block10_cell2location_12sample_spot_abundance.tsv", sep="\t", index=False)
    combined_niche.to_csv(RESULTS_DIR / "block10_cell2location_12sample_niche_HMS_MMS_LMS_abundance.tsv", sep="\t", index=False)
    combined_stats.to_csv(RESULTS_DIR / "block10_cell2location_12sample_statistics.tsv", sep="\t", index=False)
    summary_df.to_csv(RESULTS_DIR / "block10_cell2location_12sample_summary.tsv", sep="\t", index=False)
    make_combined_figure(summary_df, combined_spot)
    publication_script = BLOCK_DIR / "code" / "run_block10_make_publication_figure.py"
    if publication_script.exists():
        subprocess.run([sys.executable, str(publication_script)], check=True)
    write_readme(samples, summary_df)
    print(f"\nBlock10 completed: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
