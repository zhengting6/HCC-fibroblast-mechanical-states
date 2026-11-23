#!/usr/bin/env python3
"""Block11: stlearn spatial trajectory inference for HMS/MMS/LMS fibroblast states."""

from __future__ import annotations

import os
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


PROJECT_ROOT = find_project_root()
STLEARN_CANDIDATES = []
if os.environ.get("BLOCK11_STLEARN_PYTHON", "").strip():
    STLEARN_CANDIDATES.append(Path(os.environ["BLOCK11_STLEARN_PYTHON"]))
STLEARN_CANDIDATES.extend(
    [
        PROJECT_ROOT / ".envs" / "stlearn" / "bin" / "python",
        Path("envs/stlearn_env311/bin/python"),
    ]
)
STLEARN_PYTHON = next((p for p in STLEARN_CANDIDATES if p.is_file()), None)
if (
    STLEARN_PYTHON is not None
    and Path(sys.executable).resolve() != STLEARN_PYTHON.resolve()
    and os.environ.get("BLOCK11_NO_REEXEC") != "1"
):
    os.execv(str(STLEARN_PYTHON), [str(STLEARN_PYTHON), str(Path(__file__).resolve()), *sys.argv[1:]])


import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

try:
    import stlearn as st

    STLEARN_VERSION = getattr(st, "__version__", "installed")
except Exception:
    STLEARN_VERSION = "not importable"


BLOCK05_STATE_SUMMARY = PROJECT_ROOT / "results" / "block05_cytotrace_pseudotime" / "data" / "block05_state_summary.tsv"
BLOCK05_CORR = PROJECT_ROOT / "results" / "block05_cytotrace_pseudotime" / "data" / "block05_correlations.tsv"
BLOCK10_RUN = os.environ.get("BLOCK10_RUN_NAME", "cell2location_current_block04_12sample_v1")
BLOCK10_RESULTS = PROJECT_ROOT / "results" / "block10_sc_spatial_joint_analysis" / "results" / BLOCK10_RUN
BLOCK10_SPOT = BLOCK10_RESULTS / "block10_cell2location_12sample_spot_abundance.tsv"
BLOCK10_SUMMARY = BLOCK10_RESULTS / "block10_cell2location_12sample_summary.tsv"

OUT_ROOT = PROJECT_ROOT / "results" / "block11_spatial_trajectory_analysis"
FIG_DIR = OUT_ROOT / "figures"
DATA_DIR = OUT_ROOT / "data"
CODE_DIR = OUT_ROOT / "code"

STATE_ORDER = ["LMS", "MMS", "HMS"]
STATE_COLS = {"LMS": "Fibroblast_LMS", "MMS": "Fibroblast_MMS", "HMS": "Fibroblast_HMS"}
STATE_COLORS = {"LMS": "#2F7DB7", "MMS": "#7D5DB8", "HMS": "#CF343F"}
SITE_LABELS = {"AdjacentNormal": "Adjacent", "L": "Margin", "Tumor": "Tumor"}
SITE_CODE_ORDER = {"N": 0, "L": 1, "T": 2}
PSEUDOTIME_CMAP = LinearSegmentedColormap.from_list("block11_lms_hms", ["#2F7DB7", "#F4F1ED", "#CF343F"])

N_NEIGHBORS = int(os.environ.get("BLOCK11_N_NEIGHBORS", "12"))
N_BINS = int(os.environ.get("BLOCK11_N_BINS", "12"))
STLEARN_EPS = float(os.environ.get("BLOCK11_STLEARN_EPS", "250"))


def ensure_dirs() -> None:
    for path in [OUT_ROOT, FIG_DIR, DATA_DIR, CODE_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def ordered_samples(summary: pd.DataFrame) -> list[str]:
    tmp = summary.copy()
    tmp["_patient_order"] = pd.to_numeric(tmp["patient"], errors="coerce")
    tmp["_site_order"] = tmp["site_code"].map(SITE_CODE_ORDER).fillna(99)
    return tmp.sort_values(["_patient_order", "_site_order", "sample"])["sample"].tolist()


def robust01(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    lo, hi = np.nanpercentile(arr, [1, 99])
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        lo, hi = np.nanmin(arr), np.nanmax(arr)
    if hi <= lo:
        return np.zeros_like(arr)
    return np.clip((arr - lo) / (hi - lo), 0, 1)


def smooth_state_abundance(sample_df: pd.DataFrame, k: int = N_NEIGHBORS) -> pd.DataFrame:
    coords = sample_df[["spatial_x", "spatial_y"]].to_numpy(dtype=float)
    _, idx = cKDTree(coords).query(coords, k=min(k, len(sample_df)))
    if idx.ndim == 1:
        idx = idx[:, None]
    smoothed = sample_df.copy()
    for state, col in STATE_COLS.items():
        vals = sample_df[col].to_numpy(dtype=float)
        smoothed[f"{state}_smooth"] = vals[idx].mean(axis=1)
    total = smoothed[[f"{state}_smooth" for state in STATE_ORDER]].sum(axis=1).replace(0, np.nan)
    for state in STATE_ORDER:
        smoothed[f"{state}_share_smooth"] = (smoothed[f"{state}_smooth"] / total).fillna(0)
    smoothed["spatial_state_score"] = (
        smoothed["HMS_smooth"] - smoothed["LMS_smooth"]
    ) / smoothed[[f"{state}_smooth" for state in STATE_ORDER]].sum(axis=1).replace(0, np.nan)
    smoothed["spatial_state_score"] = smoothed["spatial_state_score"].fillna(0)
    return smoothed


def stlearn_pseudotime(sample_df: pd.DataFrame, k: int = N_NEIGHBORS) -> pd.DataFrame:
    df = smooth_state_abundance(sample_df, k=k).reset_index(drop=True)
    coords = df[["spatial_x", "spatial_y"]].to_numpy(dtype=float)
    state_score = df["spatial_state_score"].to_numpy(dtype=float)
    rank_score = pd.Series(state_score).rank(method="first").to_numpy()
    stlearn_label = pd.qcut(rank_score, 3, labels=["0", "1", "2"]).astype(str)

    coord_scale = np.nanmedian(np.linalg.norm(coords - np.nanmedian(coords, axis=0), axis=1))
    coord_scale = coord_scale if np.isfinite(coord_scale) and coord_scale > 0 else 1.0
    x = np.column_stack(
        [
            df[[f"{state}_share_smooth" for state in STATE_ORDER]].to_numpy(dtype=float),
            df[["spatial_state_score"]].to_numpy(dtype=float),
            coords / coord_scale,
        ]
    )
    adata = ad.AnnData(X=x)
    adata.obs_names = df["spot_id"].astype(str).to_numpy()
    adata.var_names = ["LMS_share", "MMS_share", "HMS_share", "HMS_minus_LMS", "spatial_x_scaled", "spatial_y_scaled"]
    adata.obs["imagecol"] = df["spatial_x"].to_numpy(dtype=float)
    adata.obs["imagerow"] = df["spatial_y"].to_numpy(dtype=float)
    adata.obs["stlearn_state_bin"] = pd.Categorical(stlearn_label, categories=["0", "1", "2"], ordered=True)
    adata.obsm["spatial"] = coords

    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=min(4, adata.n_vars - 1, adata.n_obs - 1), svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=min(max(k, 5), adata.n_obs - 1), use_rep="X_pca", random_state=0)
    adata.uns["iroot"] = int(np.nanargmin(state_score))
    st.spatial.trajectory.pseudotime(
        adata,
        use_label="stlearn_state_bin",
        eps=STLEARN_EPS,
        n_neighbors=min(max(k, 5), adata.n_obs - 1),
        use_rep="X_pca",
        threshold=0.0,
        threshold_spots=1,
        max_nodes=6,
        run_knn=False,
    )

    pseudotime = adata.obs["dpt_pseudotime"].to_numpy(dtype=float)
    rho = spearmanr(pseudotime, state_score).statistic
    if np.isfinite(rho) and rho < 0:
        pseudotime = 1.0 - pseudotime

    df["spatial_pseudotime"] = robust01(pseudotime)
    df["stlearn_state_bin"] = stlearn_label
    df["stlearn_available_paths"] = len(adata.uns.get("available_paths", []))
    df["trajectory_bin"] = np.minimum((df["spatial_pseudotime"] * N_BINS).astype(int), N_BINS - 1) + 1
    df["dominant_state_smooth"] = df[[f"{s}_smooth" for s in STATE_ORDER]].idxmax(axis=1).str.replace("_smooth", "", regex=False)
    df["root_seed"] = df.index == int(np.nanargmin(state_score))
    df["terminal_seed"] = df.index == int(np.nanargmax(state_score))
    return df


def infer_all_spots(spot: pd.DataFrame, summary: pd.DataFrame) -> pd.DataFrame:
    out = []
    for sample in ordered_samples(summary):
        sample_df = spot.loc[spot["sample"] == sample].copy()
        out.append(stlearn_pseudotime(sample_df))
    cols = [
        "sample",
        "patient",
        "site_code",
        "site",
        "spot_id",
        "spatial_x",
        "spatial_y",
        "Fibroblast_LMS",
        "Fibroblast_MMS",
        "Fibroblast_HMS",
        "LMS_smooth",
        "MMS_smooth",
        "HMS_smooth",
        "LMS_share_smooth",
        "MMS_share_smooth",
        "HMS_share_smooth",
        "spatial_state_score",
        "spatial_pseudotime",
        "trajectory_bin",
        "dominant_state_smooth",
        "stlearn_state_bin",
        "stlearn_available_paths",
        "root_seed",
        "terminal_seed",
    ]
    return pd.concat(out, ignore_index=True).loc[:, cols]


def summarize_trajectory(traj: pd.DataFrame, summary: pd.DataFrame, state_summary: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    bin_rows = []
    for (sample, bin_id), sub in traj.groupby(["sample", "trajectory_bin"], observed=True):
        row = {"sample": sample, "trajectory_bin": int(bin_id), "n_spots": int(len(sub)), "spatial_pseudotime_mean": sub["spatial_pseudotime"].mean()}
        for state in STATE_ORDER:
            row[f"{state}_smooth_mean"] = sub[f"{state}_smooth"].mean()
            row[f"{state}_share_mean"] = sub[f"{state}_share_smooth"].mean()
        bin_rows.append(row)
    bin_summary = pd.DataFrame(bin_rows)

    sample_rows = []
    for sample, sub in traj.groupby("sample", observed=True):
        meta = sub.iloc[0]
        rho_hms, p_hms = spearmanr(sub["spatial_pseudotime"], sub["HMS_share_smooth"])
        rho_lms, p_lms = spearmanr(sub["spatial_pseudotime"], sub["LMS_share_smooth"])
        rho_score, p_score = spearmanr(sub["spatial_pseudotime"], sub["spatial_state_score"])
        sample_rows.append(
            {
                "sample": sample,
                "patient": meta["patient"],
                "site_code": meta["site_code"],
                "site": meta["site"],
                "n_spots": int(len(sub)),
                "mean_spatial_pseudotime": sub["spatial_pseudotime"].mean(),
                "median_spatial_pseudotime": sub["spatial_pseudotime"].median(),
                "hms_pseudotime_spearman_r": rho_hms,
                "hms_pseudotime_spearman_p": p_hms,
                "lms_pseudotime_spearman_r": rho_lms,
                "lms_pseudotime_spearman_p": p_lms,
                "state_score_pseudotime_spearman_r": rho_score,
                "state_score_pseudotime_spearman_p": p_score,
                "root_spots": int(sub["root_seed"].sum()),
                "terminal_spots": int(sub["terminal_seed"].sum()),
            }
        )
    sample_summary = pd.DataFrame(sample_rows).set_index("sample").loc[ordered_samples(summary)].reset_index()

    sc_order = state_summary.copy()
    sc_order["MechanicalState"] = pd.Categorical(sc_order["MechanicalState"], categories=STATE_ORDER, ordered=True)
    sc_order = sc_order.sort_values("MechanicalState")
    pseudotime_col = next(
        (col for col in ["pseudotime_median", "median_pseudotime", "Monocle2_pseudotime_median", "mean_pseudotime"] if col in sc_order.columns),
        None,
    )
    if pseudotime_col is None:
        raise KeyError(f"Cannot find a single-cell pseudotime column in Block05 state summary: {sc_order.columns.tolist()}")
    sc_values = sc_order[pseudotime_col].to_numpy(dtype=float)
    if np.nanmax(sc_values) > np.nanmin(sc_values):
        sc_scaled = (sc_values - np.nanmin(sc_values)) / (np.nanmax(sc_values) - np.nanmin(sc_values))
    else:
        sc_scaled = np.linspace(0, 1, len(sc_values))
    spatial_state_positions = []
    for state in STATE_ORDER:
        weights = traj[f"{state}_smooth"].to_numpy(dtype=float)
        spatial_state_positions.append(float(np.average(traj["spatial_pseudotime"].to_numpy(dtype=float), weights=weights + 1e-9)))
    spatial_state_positions = np.asarray(spatial_state_positions, dtype=float)
    rho, p_value = spearmanr(sc_scaled, spatial_state_positions)
    concordance = pd.DataFrame(
        {
            "MechanicalState": STATE_ORDER,
            "single_cell_pseudotime_scaled": sc_scaled,
            "spatial_pseudotime_abundance_weighted_mean": spatial_state_positions,
            "global_state_order_spearman_r": rho,
            "global_state_order_spearman_p": p_value,
        }
    )
    return bin_summary, sample_summary, concordance


def scatter_spatial(ax: plt.Axes, df: pd.DataFrame, values: pd.Series, title: str, cmap=PSEUDOTIME_CMAP) -> None:
    ax.scatter(df["spatial_x"], -df["spatial_y"], s=4.4, c="#e7eaee", linewidths=0, alpha=0.72, rasterized=True)
    ax.scatter(
        df["spatial_x"],
        -df["spatial_y"],
        s=5.6,
        c=values,
        cmap=cmap,
        vmin=0,
        vmax=1,
        linewidths=0,
        alpha=0.96,
        rasterized=True,
    )
    ax.set_title(title, loc="left", fontsize=9.5, fontweight="bold", pad=2)
    ax.set_aspect("equal")
    ax.axis("off")


def draw_main_figure(traj: pd.DataFrame, summary: pd.DataFrame, bin_summary: pd.DataFrame, sample_summary: pd.DataFrame, concordance: pd.DataFrame) -> None:
    sns.set_theme(style="white", context="paper")
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.dpi": 160})
    sample_order = ordered_samples(summary)
    representative = ["HCC-1N", "HCC-2L", "HCC-2T", "HCC-3T", "HCC-4L", "HCC-4T"]
    representative = [s for s in representative if s in set(sample_order)]
    if len(representative) < 6:
        representative = sample_order[:6]

    fig = plt.figure(figsize=(18.4, 11.2), constrained_layout=False)
    outer = fig.add_gridspec(
        2,
        2,
        left=0.035,
        right=0.985,
        bottom=0.07,
        top=0.88,
        width_ratios=[1.12, 1.0],
        height_ratios=[1.02, 0.92],
        wspace=0.16,
        hspace=0.28,
    )

    atlas = outer[0, 0].subgridspec(2, 3, wspace=0.03, hspace=0.10)
    first_ax = None
    for i, sample in enumerate(representative):
        ax = fig.add_subplot(atlas[i // 3, i % 3])
        sub = traj.loc[traj["sample"] == sample]
        site = SITE_LABELS.get(str(sub["site"].iloc[0]), str(sub["site"].iloc[0]))
        scatter_spatial(ax, sub, sub["spatial_pseudotime"], f"{sample}  {site}")
        if first_ax is None:
            first_ax = ax
    box = first_ax.get_position()
    fig.text(box.x0, box.y1 + 0.018, "A. Spatial pseudotime maps from LMS-rich to HMS-rich regions", fontsize=12.6, fontweight="bold")

    ax_trend = fig.add_subplot(outer[0, 1])
    global_bins = bin_summary.groupby("trajectory_bin", as_index=False)[[f"{s}_share_mean" for s in STATE_ORDER]].mean()
    x = global_bins["trajectory_bin"].to_numpy()
    for state in STATE_ORDER:
        y = global_bins[f"{state}_share_mean"].to_numpy()
        ax_trend.plot(x, y, marker="o", linewidth=2.6, markersize=6, color=STATE_COLORS[state], label=state)
    ax_trend.set_title("B. State abundance along spatial trajectory", loc="left", fontsize=12.6, fontweight="bold", pad=8)
    ax_trend.set_xlabel("Spatial pseudotime bin")
    ax_trend.set_ylabel("Mean smoothed state share")
    ax_trend.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.0%}"))
    ax_trend.grid(axis="y", color="#e2e8f0", linewidth=0.8)
    ax_trend.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.02))
    for spine in ["top", "right"]:
        ax_trend.spines[spine].set_visible(False)

    ax_heat = fig.add_subplot(outer[1, 0])
    heat = sample_summary.set_index("sample").loc[sample_order, ["hms_pseudotime_spearman_r", "lms_pseudotime_spearman_r", "mean_spatial_pseudotime"]]
    heat = heat.rename(
        columns={
            "hms_pseudotime_spearman_r": "HMS~pseudotime r",
            "lms_pseudotime_spearman_r": "LMS~pseudotime r",
            "mean_spatial_pseudotime": "mean pseudotime",
        }
    )
    sns.heatmap(
        heat,
        ax=ax_heat,
        cmap="vlag",
        center=0,
        annot=True,
        fmt=".2f",
        linewidths=0.7,
        linecolor="white",
        cbar_kws={"label": "value", "shrink": 0.72},
        annot_kws={"fontsize": 8},
    )
    ax_heat.set_title("C. Per-section trajectory concordance metrics", loc="left", fontsize=12.6, fontweight="bold", pad=8)
    ax_heat.set_xlabel("")
    ax_heat.set_ylabel("")
    ax_heat.tick_params(axis="x", rotation=0, labelsize=9)
    ax_heat.tick_params(axis="y", rotation=0, labelsize=8)

    ax_sc = fig.add_subplot(outer[1, 1])
    polarity = sample_summary.set_index("sample").loc[
        sample_order,
        [
            "site_code",
            "lms_pseudotime_spearman_r",
            "state_score_pseudotime_spearman_r",
            "hms_pseudotime_spearman_r",
        ],
    ].reset_index()
    y = np.arange(polarity.shape[0])
    site_colors = {"N": "#2a9d8f", "L": "#f4a261", "T": "#e76f51"}
    for i, row in polarity.iterrows():
        ax_sc.plot(
            [row["lms_pseudotime_spearman_r"], row["hms_pseudotime_spearman_r"]],
            [i, i],
            color="#d7dde5",
            linewidth=5.0,
            solid_capstyle="round",
            zorder=1,
        )
        ax_sc.scatter(row["lms_pseudotime_spearman_r"], i, s=88, color=STATE_COLORS["LMS"], edgecolor="white", linewidth=0.8, zorder=3)
        ax_sc.scatter(row["state_score_pseudotime_spearman_r"], i, s=78, color="#252a31", edgecolor="white", linewidth=0.8, zorder=4)
        ax_sc.scatter(row["hms_pseudotime_spearman_r"], i, s=88, color=STATE_COLORS["HMS"], edgecolor="white", linewidth=0.8, zorder=3)
        ax_sc.scatter(-1.075, i, s=95, marker="s", color=site_colors.get(str(row["site_code"]), "#8a8f98"), edgecolor="white", linewidth=0.7, clip_on=False, zorder=5)
        ax_sc.text(-1.075, i, str(row["site_code"]), color="white", ha="center", va="center", fontsize=6.6, fontweight="bold", clip_on=False, zorder=6)

    lms_median = polarity["lms_pseudotime_spearman_r"].median()
    hms_median = polarity["hms_pseudotime_spearman_r"].median()
    score_median = polarity["state_score_pseudotime_spearman_r"].median()
    ax_sc.axvspan(-1, -0.55, color="#eaf3fb", alpha=0.85, zorder=0)
    ax_sc.axvspan(0.55, 1, color="#fff0f0", alpha=0.85, zorder=0)
    ax_sc.axvline(0, color="#2f3640", linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
    ax_sc.axvline(lms_median, color=STATE_COLORS["LMS"], linewidth=1.9, linestyle=(0, (2, 2)), zorder=2)
    ax_sc.axvline(hms_median, color=STATE_COLORS["HMS"], linewidth=1.9, linestyle=(0, (2, 2)), zorder=2)
    ax_sc.axvline(score_median, color="#252a31", linewidth=1.5, linestyle=(0, (2, 2)), zorder=2)
    ax_sc.text(lms_median, -0.85, f"LMS median {lms_median:.2f}", ha="center", va="top", fontsize=8.4, color=STATE_COLORS["LMS"], fontweight="bold")
    ax_sc.text(score_median, -0.85, f"score median {score_median:.2f}", ha="center", va="top", fontsize=8.4, color="#252a31", fontweight="bold")
    ax_sc.text(hms_median, -0.85, f"HMS median {hms_median:.2f}", ha="center", va="top", fontsize=8.4, color=STATE_COLORS["HMS"], fontweight="bold")
    ax_sc.set_title("D. Per-section LMS-to-HMS spatial polarity", loc="left", fontsize=12.6, fontweight="bold", pad=8)
    ax_sc.set_xlabel("Spearman r with spatial pseudotime")
    ax_sc.set_ylabel("")
    ax_sc.set_yticks(y)
    ax_sc.set_yticklabels(polarity["sample"], fontsize=8.0)
    ax_sc.invert_yaxis()
    ax_sc.set_xlim(-1.12, 1.02)
    ax_sc.set_ylim(len(y) - 0.35, -1.02)
    ax_sc.grid(axis="x", color="#e2e8f0", linewidth=0.8)
    ax_sc.legend(
        handles=[
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=STATE_COLORS["LMS"], markeredgecolor="white", markersize=8, label="LMS"),
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor="#252a31", markeredgecolor="white", markersize=8, label="HMS-LMS score"),
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=STATE_COLORS["HMS"], markeredgecolor="white", markersize=8, label="HMS"),
        ],
        frameon=False,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.55, 1.02),
        columnspacing=1.3,
    )
    for spine in ["top", "right", "left"]:
        ax_sc.spines[spine].set_visible(False)

    fig.suptitle("Block11. Spatial trajectory inference of fibroblast mechanical states", fontsize=16.6, fontweight="bold", y=0.985)
    fig.text(
        0.035,
        0.032,
        f"stlearn {STLEARN_VERSION}; spatial neighbor smoothing k={N_NEIGHBORS}; graph roots are LMS-rich spots and terminals are HMS-rich spots within each section.",
        fontsize=8.8,
        color="#4b5563",
        ha="left",
    )
    fig.savefig(FIG_DIR / "Block11_spatial_trajectory_main_figure.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block11_spatial_trajectory_main_figure.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def save_individual_figures(traj: pd.DataFrame, summary: pd.DataFrame, bin_summary: pd.DataFrame, sample_summary: pd.DataFrame) -> None:
    sns.set_theme(style="white", context="paper")
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.dpi": 160})
    sample_order = ordered_samples(summary)

    fig_a = plt.figure(figsize=(11.0, 13.0), constrained_layout=False)
    atlas = fig_a.add_gridspec(4, 3, left=0.035, right=0.985, bottom=0.035, top=0.94, wspace=0.03, hspace=0.10)
    first_ax = None
    for i, sample in enumerate(sample_order):
        ax = fig_a.add_subplot(atlas[i // 3, i % 3])
        sub = traj.loc[traj["sample"] == sample]
        site = SITE_LABELS.get(str(sub["site"].iloc[0]), str(sub["site"].iloc[0]))
        scatter_spatial(ax, sub, sub["spatial_pseudotime"], f"{sample}  {site}")
        if first_ax is None:
            first_ax = ax
    box = first_ax.get_position()
    fig_a.text(box.x0, box.y1 + 0.018, "A. All-section stlearn spatial pseudotime maps", fontsize=12.6, fontweight="bold")
    fig_a.savefig(FIG_DIR / "Block11_panel_A_all_section_spatial_pseudotime_maps.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig_a.savefig(FIG_DIR / "Block11_panel_A_all_section_spatial_pseudotime_maps.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_a)

    for sample in sample_order:
        fig_s = plt.figure(figsize=(5.0, 4.2), constrained_layout=False)
        ax_s = fig_s.add_axes([0.03, 0.03, 0.94, 0.88])
        sub = traj.loc[traj["sample"] == sample]
        site = SITE_LABELS.get(str(sub["site"].iloc[0]), str(sub["site"].iloc[0]))
        scatter_spatial(ax_s, sub, sub["spatial_pseudotime"], f"{sample}  {site}")
        fig_s.savefig(FIG_DIR / f"Block11_{sample}_spatial_pseudotime_map.png", dpi=300, bbox_inches="tight", facecolor="white")
        fig_s.savefig(FIG_DIR / f"Block11_{sample}_spatial_pseudotime_map.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig_s)

    fig_b = plt.figure(figsize=(6.4, 4.4), constrained_layout=False)
    ax_b = fig_b.add_axes([0.14, 0.14, 0.82, 0.76])
    global_bins = bin_summary.groupby("trajectory_bin", as_index=False)[[f"{s}_share_mean" for s in STATE_ORDER]].mean()
    x = global_bins["trajectory_bin"].to_numpy()
    for state in STATE_ORDER:
        ax_b.plot(x, global_bins[f"{state}_share_mean"].to_numpy(), marker="o", linewidth=2.6, markersize=6, color=STATE_COLORS[state], label=state)
    ax_b.set_title("B. State abundance along spatial trajectory", loc="left", fontsize=12.0, fontweight="bold", pad=8)
    ax_b.set_xlabel("Spatial pseudotime bin")
    ax_b.set_ylabel("Mean smoothed state share")
    ax_b.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.0%}"))
    ax_b.grid(axis="y", color="#e2e8f0", linewidth=0.8)
    ax_b.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.04))
    for spine in ["top", "right"]:
        ax_b.spines[spine].set_visible(False)
    fig_b.savefig(FIG_DIR / "Block11_panel_B_state_abundance_along_spatial_pseudotime.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig_b.savefig(FIG_DIR / "Block11_panel_B_state_abundance_along_spatial_pseudotime.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_b)

    fig_c = plt.figure(figsize=(7.2, 5.6), constrained_layout=False)
    ax_c = fig_c.add_axes([0.20, 0.14, 0.72, 0.76])
    heat = sample_summary.set_index("sample").loc[sample_order, ["hms_pseudotime_spearman_r", "lms_pseudotime_spearman_r", "mean_spatial_pseudotime"]]
    heat = heat.rename(
        columns={
            "hms_pseudotime_spearman_r": "HMS~pseudotime r",
            "lms_pseudotime_spearman_r": "LMS~pseudotime r",
            "mean_spatial_pseudotime": "mean pseudotime",
        }
    )
    sns.heatmap(heat, ax=ax_c, cmap="vlag", center=0, annot=True, fmt=".2f", linewidths=0.7, linecolor="white", cbar_kws={"label": "value", "shrink": 0.72}, annot_kws={"fontsize": 8})
    ax_c.set_title("C. Per-section trajectory concordance metrics", loc="left", fontsize=12.0, fontweight="bold", pad=8)
    ax_c.set_xlabel("")
    ax_c.set_ylabel("")
    ax_c.tick_params(axis="x", rotation=0, labelsize=8.5)
    ax_c.tick_params(axis="y", rotation=0, labelsize=8)
    fig_c.savefig(FIG_DIR / "Block11_panel_C_per_section_concordance_metrics.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig_c.savefig(FIG_DIR / "Block11_panel_C_per_section_concordance_metrics.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_c)

    fig_d = plt.figure(figsize=(8.6, 6.0), constrained_layout=False)
    ax_d = fig_d.add_axes([0.17, 0.13, 0.78, 0.76])
    polarity = sample_summary.set_index("sample").loc[
        sample_order,
        ["site_code", "lms_pseudotime_spearman_r", "state_score_pseudotime_spearman_r", "hms_pseudotime_spearman_r"],
    ].reset_index()
    y = np.arange(polarity.shape[0])
    for i, row in polarity.iterrows():
        ax_d.plot([row["lms_pseudotime_spearman_r"], row["hms_pseudotime_spearman_r"]], [i, i], color="#d7dde5", linewidth=5.0, solid_capstyle="round", zorder=1)
        ax_d.scatter(row["lms_pseudotime_spearman_r"], i, s=88, color=STATE_COLORS["LMS"], edgecolor="white", linewidth=0.8, zorder=3)
        ax_d.scatter(row["state_score_pseudotime_spearman_r"], i, s=78, color="#252a31", edgecolor="white", linewidth=0.8, zorder=4)
        ax_d.scatter(row["hms_pseudotime_spearman_r"], i, s=88, color=STATE_COLORS["HMS"], edgecolor="white", linewidth=0.8, zorder=3)
    ax_d.axvline(0, color="#2f3640", linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
    ax_d.set_title("D. Per-section LMS-to-HMS spatial polarity", loc="left", fontsize=12.0, fontweight="bold", pad=8)
    ax_d.set_xlabel("Spearman r with stlearn spatial pseudotime")
    ax_d.set_yticks(y)
    ax_d.set_yticklabels(polarity["sample"], fontsize=8.0)
    ax_d.invert_yaxis()
    ax_d.set_xlim(-1.02, 1.02)
    ax_d.grid(axis="x", color="#e2e8f0", linewidth=0.8)
    ax_d.legend(
        handles=[
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=STATE_COLORS["LMS"], markeredgecolor="white", markersize=8, label="LMS"),
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor="#252a31", markeredgecolor="white", markersize=8, label="HMS-LMS score"),
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=STATE_COLORS["HMS"], markeredgecolor="white", markersize=8, label="HMS"),
        ],
        frameon=False,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.55, 1.03),
        columnspacing=1.0,
    )
    for spine in ["top", "right", "left"]:
        ax_d.spines[spine].set_visible(False)
    fig_d.savefig(FIG_DIR / "Block11_panel_D_LMS_to_HMS_spatial_polarity.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig_d.savefig(FIG_DIR / "Block11_panel_D_LMS_to_HMS_spatial_polarity.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_d)


def write_outputs(traj: pd.DataFrame, bin_summary: pd.DataFrame, sample_summary: pd.DataFrame, concordance: pd.DataFrame) -> None:
    traj.to_csv(DATA_DIR / "block11_spatial_pseudotime_by_spot.tsv", sep="\t", index=False)
    bin_summary.to_csv(DATA_DIR / "block11_state_abundance_along_spatial_pseudotime.tsv", sep="\t", index=False)
    sample_summary.to_csv(DATA_DIR / "block11_spatial_trajectory_by_sample.tsv", sep="\t", index=False)
    concordance.to_csv(DATA_DIR / "block11_sc_spatial_trajectory_concordance.tsv", sep="\t", index=False)

    # Backward-compatible filenames for downstream scripts that already look for them.
    wide = bin_summary.groupby("trajectory_bin", as_index=False)[[f"{s}_share_mean" for s in STATE_ORDER]].mean()
    wide = wide.rename(columns={f"{s}_share_mean": s for s in STATE_ORDER})
    wide.to_csv(DATA_DIR / "block11_trajectory.tsv", sep="\t", index=False)
    wide.rename(columns={"trajectory_bin": "pseudotime_bin"}).to_csv(DATA_DIR / "block11_trajectory_data.tsv", sep="\t", index=False)


def write_readme(sample_summary: pd.DataFrame, concordance: pd.DataFrame) -> None:
    rho = float(concordance["global_state_order_spearman_r"].iloc[0])
    p_value = float(concordance["global_state_order_spearman_p"].iloc[0])
    readme = f"""# Block 11: spatial trajectory analysis

This block performs stlearn spatial trajectory inference on the completed Block10 HRA000437 cell2location outputs.

## Method

- Input: `results/block10_sc_spatial_joint_analysis/results/{BLOCK10_RUN}/block10_cell2location_12sample_spot_abundance.tsv`
- Spatial method: `stlearn.spatial.trajectory.pseudotime` on per-section AnnData objects built from Block10 HMS/MMS/LMS cell2location abundance and spot coordinates.
- Root definition: LMS-rich spots in each spatial section.
- Orientation check: pseudotime is oriented so HMS-LMS spatial-state score increases along the trajectory.
- Trajectory tested: LMS -> MMS -> HMS, matching the Block05 single-cell pseudotime/CytoTRACE ordering.
- stlearn environment: `{STLEARN_VERSION}`
- Spatial neighbors: `{N_NEIGHBORS}`
- stlearn DBSCAN epsilon: `{STLEARN_EPS}`

## Outputs

- `figures/Block11_spatial_trajectory_main_figure.png`
- `figures/Block11_spatial_trajectory_main_figure.pdf`
- `figures/Block11_panel_A_all_section_spatial_pseudotime_maps.png`
- `figures/Block11_panel_B_state_abundance_along_spatial_pseudotime.png`
- `figures/Block11_panel_C_per_section_concordance_metrics.png`
- `figures/Block11_panel_D_LMS_to_HMS_spatial_polarity.png`
- `figures/Block11_<sample>_spatial_pseudotime_map.png`
- `data/block11_spatial_pseudotime_by_spot.tsv`
- `data/block11_state_abundance_along_spatial_pseudotime.tsv`
- `data/block11_spatial_trajectory_by_sample.tsv`
- `data/block11_sc_spatial_trajectory_concordance.tsv`

## Quick summary

- Spatial sections analyzed: `{sample_summary.shape[0]}`
- Total QC spots assigned spatial pseudotime: `{int(sample_summary["n_spots"].sum())}`
- Single-cell/spatial state-order Spearman r: `{rho:.3f}`
- Single-cell/spatial state-order p-value: `{p_value:.3g}`
"""
    (OUT_ROOT / "README.md").write_text(readme)

    lines = [
        f"method\tstlearn.spatial.trajectory.pseudotime from Block10 cell2location HMS/MMS/LMS abundance",
        f"stlearn_version\t{STLEARN_VERSION}",
        f"spatial_sections\t{sample_summary.shape[0]}",
        f"total_spots\t{int(sample_summary['n_spots'].sum())}",
        f"spatial_neighbors\t{N_NEIGHBORS}",
        f"stlearn_eps\t{STLEARN_EPS:g}",
        f"master_figure\t{FIG_DIR / 'Block11_spatial_trajectory_main_figure.png'}",
        "individual_panels\tBlock11_panel_A_all_section_spatial_pseudotime_maps.png; Block11_panel_B_state_abundance_along_spatial_pseudotime.png; Block11_panel_C_per_section_concordance_metrics.png; Block11_panel_D_LMS_to_HMS_spatial_polarity.png; per-sample Block11_<sample>_spatial_pseudotime_map.png",
        f"state_order_spearman_r\t{rho:.6g}",
        f"state_order_spearman_p\t{p_value:.6g}",
    ]
    (OUT_ROOT / "summary.txt").write_text("\n".join(lines) + "\n")


def main() -> None:
    ensure_dirs()
    if not BLOCK10_SPOT.exists():
        raise FileNotFoundError(f"Missing Block10 spot abundance table: {BLOCK10_SPOT}")
    spot = pd.read_csv(BLOCK10_SPOT, sep="\t")
    summary = pd.read_csv(BLOCK10_SUMMARY, sep="\t")
    state_summary = pd.read_csv(BLOCK05_STATE_SUMMARY, sep="\t")

    traj = infer_all_spots(spot, summary)
    bin_summary, sample_summary, concordance = summarize_trajectory(traj, summary, state_summary)
    write_outputs(traj, bin_summary, sample_summary, concordance)
    draw_main_figure(traj, summary, bin_summary, sample_summary, concordance)
    save_individual_figures(traj, summary, bin_summary, sample_summary)
    write_readme(sample_summary, concordance)
    print(f"Block11 spatial trajectory completed: {OUT_ROOT}")


if __name__ == "__main__":
    main()
