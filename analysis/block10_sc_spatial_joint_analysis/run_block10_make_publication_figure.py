#!/usr/bin/env python3
"""Draw a spatial-first Block10 cell2location publication figure."""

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

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
import seaborn as sns

BLOCK_DIR = ROOT / "results" / "block10_sc_spatial_joint_analysis"
RUN_NAME = os.environ.get("BLOCK10_RUN_NAME", "cell2location_current_block04_12sample_v1")
RESULTS_DIR = BLOCK_DIR / "results" / RUN_NAME
FIGURES_DIR = BLOCK_DIR / "figures" / RUN_NAME

STATE_COLS = {"HMS": "Fibroblast_HMS", "MMS": "Fibroblast_MMS", "LMS": "Fibroblast_LMS"}
STATE_ORDER = ["HMS", "MMS", "LMS"]
STATE_RGB = {
    "HMS": np.array([0.80, 0.20, 0.23]),
    "MMS": np.array([0.50, 0.36, 0.72]),
    "LMS": np.array([0.18, 0.48, 0.72]),
}
SITE_LABELS = {"AdjacentNormal": "Adjacent", "Tumor": "Tumor", "L": "Margin"}
SITE_CODE_LABELS = {"N": "Adjacent", "L": "Margin", "T": "Tumor"}
SITE_CODE_ORDER = {"N": 0, "L": 1, "T": 2}
SITE_CODE_COLORS = {"N": "#2a9d8f", "L": "#f4a261", "T": "#e76f51"}
BALANCE_CMAP = LinearSegmentedColormap.from_list("hms_lms_balance", ["#2f6f9f", "#f3f0eb", "#bd3f4a"])


def read_tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    spot = pd.read_csv(RESULTS_DIR / "block10_cell2location_12sample_spot_abundance.tsv", sep="\t")
    summary = pd.read_csv(RESULTS_DIR / "block10_cell2location_12sample_summary.tsv", sep="\t")
    return spot, summary


def robust01(values: pd.Series | np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    lo, hi = np.nanpercentile(arr, [2, 98])
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        lo, hi = np.nanmin(arr), np.nanmax(arr)
    if hi <= lo:
        return np.zeros_like(arr, dtype=float)
    return np.clip((arr - lo) / (hi - lo), 0, 1)


def sample_title(df: pd.DataFrame, sample: str) -> str:
    site = str(df["site"].iloc[0])
    return f"{sample}  {SITE_LABELS.get(site, site)}"


def ordered_samples(summary: pd.DataFrame) -> list[str]:
    tmp = summary.copy()
    tmp["_patient_order"] = pd.to_numeric(tmp["patient"], errors="coerce")
    tmp["_site_order"] = tmp["site_code"].map(SITE_CODE_ORDER).fillna(99)
    return tmp.sort_values(["_patient_order", "_site_order", "sample"])["sample"].tolist()


def prep_state_scaled(df: pd.DataFrame) -> np.ndarray:
    return np.column_stack([robust01(df[STATE_COLS[state]]) for state in STATE_ORDER])


def enrichment_colors(df: pd.DataFrame) -> np.ndarray:
    scaled = prep_state_scaled(df)
    top_idx = scaled.argmax(axis=1)
    base = np.vstack([STATE_RGB[STATE_ORDER[i]] for i in top_idx])
    background = np.array([0.88, 0.89, 0.86])
    intensity = 0.22 + 0.78 * np.clip(scaled.max(axis=1), 0, 1)
    colors = background * (1 - intensity[:, None]) + base * intensity[:, None]
    low_signal = scaled.max(axis=1) < 0.04
    colors[low_signal] = np.array([0.86, 0.86, 0.83])
    return np.clip(colors, 0, 1)


def composite_colors(df: pd.DataFrame) -> np.ndarray:
    scaled = prep_state_scaled(df)
    weights = scaled / np.maximum(scaled.sum(axis=1, keepdims=True), 1e-9)
    mixed = (
        weights[:, [0]] * STATE_RGB["HMS"]
        + weights[:, [1]] * STATE_RGB["MMS"]
        + weights[:, [2]] * STATE_RGB["LMS"]
    )
    intensity = 0.25 + 0.75 * np.clip(scaled.max(axis=1), 0, 1)
    background = np.array([0.94, 0.94, 0.92])
    colors = background * (1 - intensity[:, None]) + mixed * intensity[:, None]
    return np.clip(colors, 0, 1)


def scatter_color(ax: plt.Axes, df: pd.DataFrame, colors: np.ndarray, title: str, size: float) -> None:
    ax.scatter(df["spatial_x"], -df["spatial_y"], s=size, c=colors, linewidths=0, alpha=0.98, rasterized=True)
    ax.set_title(title, loc="left", fontsize=8.6, fontweight="bold", pad=1.5)
    ax.set_aspect("equal")
    ax.axis("off")


def scatter_value(
    ax: plt.Axes,
    df: pd.DataFrame,
    values: np.ndarray,
    title: str,
    *,
    cmap,
    vmin: float,
    vmax: float,
    size: float,
) -> object:
    ax.scatter(df["spatial_x"], -df["spatial_y"], s=size, c="#e9ecef", linewidths=0, alpha=0.85, rasterized=True)
    scp = ax.scatter(
        df["spatial_x"],
        -df["spatial_y"],
        s=size * 1.2,
        c=values,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        linewidths=0,
        alpha=0.97,
        rasterized=True,
    )
    ax.set_title(title, loc="left", fontsize=9.0, fontweight="bold", pad=2)
    ax.set_aspect("equal")
    ax.axis("off")
    return scp


def panel_heading(fig: plt.Figure, ax: plt.Axes, label: str, text: str) -> None:
    box = ax.get_position()
    fig.text(box.x0, box.y1 + 0.012, f"{label}. {text}", ha="left", va="bottom", fontsize=11.5, fontweight="bold")


def draw_state_legend(ax: plt.Axes) -> None:
    ax.axis("off")
    ax.text(0.0, 0.95, "Relative state enrichment", fontsize=9.5, fontweight="bold", transform=ax.transAxes)
    for i, state in enumerate(STATE_ORDER):
        y = 0.70 - i * 0.23
        ax.scatter([0.08], [y], s=130, color=STATE_RGB[state], transform=ax.transAxes)
        ax.text(0.20, y, state, va="center", fontsize=9, transform=ax.transAxes)
    ax.text(
        0.0,
        0.03,
        "Color shows the strongest within-section\nfibroblast mechanical-state enrichment.",
        fontsize=7.3,
        color="#4b5563",
        transform=ax.transAxes,
    )


def draw_atlas(fig: plt.Figure, gs, spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    sub = gs.subgridspec(4, 3, wspace=0.02, hspace=0.09)
    sample_order = ordered_samples(summary)
    first_ax = None
    for idx, sample in enumerate(sample_order):
        ax = fig.add_subplot(sub[idx // 3, idx % 3])
        sdf = spot.loc[spot["sample"] == sample]
        scatter_color(ax, sdf, enrichment_colors(sdf), sample_title(sdf, sample), size=5.2)
        if first_ax is None:
            first_ax = ax
    panel_heading(fig, first_ax, "A", "Twelve-section fibroblast mechanical-state enrichment atlas")


def draw_triptych(fig: plt.Figure, gs, spot: pd.DataFrame, summary: pd.DataFrame) -> str:
    tumor = summary.loc[summary["site"].eq("Tumor")].sort_values("hms_mean_abundance", ascending=False)
    sample = tumor["sample"].iloc[0] if not tumor.empty else summary["sample"].iloc[0]
    sdf = spot.loc[spot["sample"] == sample]
    sub = gs.subgridspec(1, 3, wspace=0.03)
    axes = []
    last = None
    for idx, state in enumerate(STATE_ORDER):
        ax = fig.add_subplot(sub[0, idx])
        values = sdf[STATE_COLS[state]].to_numpy()
        vmin, vmax = np.nanpercentile(values, [2, 98])
        last = scatter_value(
            ax,
            sdf,
            values,
            f"{state}",
            cmap={"HMS": "Reds", "MMS": "Purples", "LMS": "Blues"}[state],
            vmin=float(vmin),
            vmax=float(vmax),
            size=8.6,
        )
        axes.append(ax)
    panel_heading(fig, axes[0], "B", f"Representative tumor section {sample}: state-resolved abundance")
    cbar = fig.colorbar(last, ax=axes, fraction=0.022, pad=0.006)
    cbar.ax.tick_params(labelsize=7, length=2)
    cbar.set_label("abundance", fontsize=8)
    return sample


def draw_composite(fig: plt.Figure, gs, spot: pd.DataFrame, sample: str) -> None:
    sub = gs.subgridspec(1, 3, width_ratios=[1.0, 1.0, 0.46], wspace=0.03)
    sdf = spot.loc[spot["sample"] == sample]
    ax1 = fig.add_subplot(sub[0, 0])
    scatter_color(ax1, sdf, composite_colors(sdf), "RGB-like state mixture", size=9.0)
    ax2 = fig.add_subplot(sub[0, 1])
    scatter_color(ax2, sdf, enrichment_colors(sdf), "Dominant enriched state", size=9.0)
    ax3 = fig.add_subplot(sub[0, 2])
    draw_state_legend(ax3)
    panel_heading(fig, ax1, "C", f"Spatial state mixture and dominance in {sample}")


def draw_tumor_balance(fig: plt.Figure, gs, spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    tumors = summary.loc[summary["site"].eq("Tumor")].sort_values("sample")["sample"].tolist()
    sub = gs.subgridspec(1, len(tumors), wspace=0.035)
    balance_all = spot.loc[spot["sample"].isin(tumors), "Fibroblast_HMS"] - spot.loc[spot["sample"].isin(tumors), "Fibroblast_LMS"]
    vmax = float(np.nanpercentile(np.abs(balance_all), 98))
    vmax = max(vmax, 0.20)
    axes = []
    last = None
    for idx, sample in enumerate(tumors):
        ax = fig.add_subplot(sub[0, idx])
        sdf = spot.loc[spot["sample"] == sample]
        values = (sdf["Fibroblast_HMS"] - sdf["Fibroblast_LMS"]).to_numpy()
        last = scatter_value(ax, sdf, values, sample, cmap=BALANCE_CMAP, vmin=-vmax, vmax=vmax, size=6.2)
        axes.append(ax)
    panel_heading(fig, axes[0], "D", "Tumor sections: HMS-LMS spatial balance")
    cbar = fig.colorbar(last, ax=axes, fraction=0.018, pad=0.006)
    cbar.ax.tick_params(labelsize=7, length=2)
    cbar.set_label("HMS - LMS", fontsize=8)


def draw_sample_matrix(fig: plt.Figure, gs, summary: pd.DataFrame) -> None:
    ax = fig.add_subplot(gs)
    matrix = (
        summary.set_index("sample")[["hms_mean_abundance", "mms_mean_abundance", "lms_mean_abundance"]]
        .rename(columns={"hms_mean_abundance": "HMS", "mms_mean_abundance": "MMS", "lms_mean_abundance": "LMS"})
        .loc[ordered_samples(summary)]
    )
    sns.heatmap(
        matrix,
        ax=ax,
        cmap=sns.light_palette("#bd3f4a", as_cmap=True),
        annot=True,
        fmt=".2f",
        linewidths=0.8,
        linecolor="white",
        cbar=False,
        annot_kws={"fontsize": 7.5},
    )
    ax.set_title("E. Sample-level mean abundance", loc="left", fontsize=10.5, fontweight="bold", pad=4)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="x", rotation=0, labelsize=8)
    ax.tick_params(axis="y", rotation=0, labelsize=7)


def abundance_matrix(summary: pd.DataFrame) -> pd.DataFrame:
    sample_order = ordered_samples(summary)
    return (
        summary.set_index("sample")[["hms_mean_abundance", "mms_mean_abundance", "lms_mean_abundance"]]
        .rename(columns={"hms_mean_abundance": "HMS", "mms_mean_abundance": "MMS", "lms_mean_abundance": "LMS"})
        .loc[sample_order, STATE_ORDER]
    )


def dominant_state_proportions(spot: pd.DataFrame, summary: pd.DataFrame) -> pd.DataFrame:
    sample_order = ordered_samples(summary)
    dom = spot[["sample", *[STATE_COLS[state] for state in STATE_ORDER]]].copy()
    dom["dominant_state"] = dom[[STATE_COLS[state] for state in STATE_ORDER]].idxmax(axis=1).str.replace("Fibroblast_", "", regex=False)
    counts = dom.groupby(["sample", "dominant_state"], observed=True).size().rename("spots").reset_index()
    counts["proportion"] = counts["spots"] / counts.groupby("sample")["spots"].transform("sum")
    prop = (
        counts.pivot(index="sample", columns="dominant_state", values="proportion")
        .reindex(index=sample_order, columns=STATE_ORDER)
        .fillna(0)
    )
    return prop


def sample_meta(summary: pd.DataFrame) -> pd.DataFrame:
    cols = ["sample", "patient", "site_code", "site", "spots"]
    return summary.loc[:, cols].set_index("sample").loc[ordered_samples(summary)]


def make_quant_tables(spot: pd.DataFrame, summary: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    abund = abundance_matrix(summary)
    prop = dominant_state_proportions(spot, summary)
    meta = sample_meta(summary)

    abund_share = abund.div(abund.sum(axis=1), axis=0)
    abund_out = (
        abund.reset_index()
        .melt(id_vars="sample", var_name="state", value_name="mean_abundance")
        .merge(
            abund_share.reset_index().melt(id_vars="sample", var_name="state", value_name="mean_abundance_share"),
            on=["sample", "state"],
            how="left",
        )
        .merge(meta.reset_index(), on="sample", how="left")
    )
    abund_out = abund_out[["sample", "patient", "site_code", "site", "spots", "state", "mean_abundance", "mean_abundance_share"]]

    prop_out = (
        prop.reset_index()
        .melt(id_vars="sample", var_name="dominant_state", value_name="proportion")
        .merge(meta.reset_index(), on="sample", how="left")
    )
    prop_out = prop_out[["sample", "patient", "site_code", "site", "spots", "dominant_state", "proportion"]]

    dom_call = pd.DataFrame(
        {
            "sample": prop.index,
            "dominant_state": prop.idxmax(axis=1).to_numpy(),
            "dominant_state_proportion": prop.max(axis=1).to_numpy(),
            "hms_mean_abundance": abund["HMS"].to_numpy(),
            "mms_mean_abundance": abund["MMS"].to_numpy(),
            "lms_mean_abundance": abund["LMS"].to_numpy(),
            "hms_mean_abundance_share": abund_share["HMS"].to_numpy(),
            "mms_mean_abundance_share": abund_share["MMS"].to_numpy(),
            "lms_mean_abundance_share": abund_share["LMS"].to_numpy(),
        }
    ).merge(meta.reset_index(), on="sample", how="left")
    dom_call = dom_call[
        [
            "sample",
            "patient",
            "site_code",
            "site",
            "spots",
            "dominant_state",
            "dominant_state_proportion",
            "hms_mean_abundance",
            "mms_mean_abundance",
            "lms_mean_abundance",
            "hms_mean_abundance_share",
            "mms_mean_abundance_share",
            "lms_mean_abundance_share",
        ]
    ]

    abund_out.to_csv(RESULTS_DIR / "block10_HMS_MMS_LMS_abundance_by_sample.tsv", sep="\t", index=False)
    prop_out.to_csv(RESULTS_DIR / "block10_dominant_state_proportion_by_sample.tsv", sep="\t", index=False)
    dom_call.to_csv(RESULTS_DIR / "block10_dominant_state_call_by_sample.tsv", sep="\t", index=False)
    return abund, prop, dom_call


def draw_patient_bands(ax: plt.Axes, meta: pd.DataFrame, *, x_min: float | None = None, x_max: float | None = None) -> None:
    patients = meta["patient"].astype(str).tolist()
    start = 0
    for i in range(1, len(patients) + 1):
        if i == len(patients) or patients[i] != patients[start]:
            if int(meta["patient"].iloc[start]) % 2 == 0:
                kwargs = {"color": "#f6f7f9", "zorder": 0}
                if x_min is None or x_max is None:
                    ax.axhspan(start - 0.5, i - 0.5, **kwargs)
                else:
                    ax.fill_between([x_min, x_max], start - 0.5, i - 0.5, **kwargs)
            start = i


def draw_site_strip(ax: plt.Axes, meta: pd.DataFrame, x: float) -> None:
    y = np.arange(meta.shape[0])
    colors = [SITE_CODE_COLORS.get(str(code), "#8a8f98") for code in meta["site_code"]]
    ax.scatter(np.repeat(x, len(y)), y, s=92, marker="s", color=colors, edgecolor="white", linewidth=0.7, zorder=4)
    for yi, code in zip(y, meta["site_code"].astype(str)):
        ax.text(x, yi, code, ha="center", va="center", fontsize=6.8, fontweight="bold", color="white", zorder=5)


def draw_abundance_bubble_matrix(
    ax: plt.Axes,
    abund: pd.DataFrame,
    meta: pd.DataFrame,
    *,
    panel_label: str = "A",
) -> None:
    y = np.arange(abund.shape[0])
    x = np.arange(len(STATE_ORDER))
    max_value = float(np.nanmax(abund.to_numpy()))
    min_value = float(np.nanmin(abund.to_numpy()))
    span = max(max_value - min_value, 1e-6)
    draw_patient_bands(ax, meta)
    draw_site_strip(ax, meta, -0.58)

    for x_i, state in enumerate(STATE_ORDER):
        values = abund[state].to_numpy(dtype=float)
        sizes = 240 + 760 * (values - min_value) / span
        rgba = np.tile(STATE_RGB[state], (len(values), 1))
        ax.scatter(
            np.repeat(x_i, len(values)),
            y,
            s=sizes,
            color=rgba,
            alpha=0.78,
            edgecolor="white",
            linewidth=1.25,
            zorder=3,
        )
        for y_i, value in enumerate(values):
            ax.text(x_i, y_i, f"{value:.2f}", ha="center", va="center", fontsize=8.1, color="#20242a", fontweight="bold", zorder=5)

    for x_i in x:
        ax.axvline(x_i, color="#e3e7eb", linewidth=0.8, zorder=1)
    for split in [2.5, 5.5, 8.5]:
        ax.axhline(split, color="#cbd2d9", linewidth=1.1, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(abund.index.tolist(), fontsize=8.3)
    ax.set_xticks(x)
    ax.set_xticklabels(STATE_ORDER, fontsize=10, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.85, 2.62)
    ax.set_ylim(len(y) - 0.42, -0.58)
    ax.set_title(
        f"{panel_label}. 12-section HMS/MMS/LMS abundance quantification",
        loc="left",
        fontsize=12.2,
        fontweight="bold",
        pad=8,
    )
    ax.set_xlabel("")
    ax.set_ylabel("")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)


def draw_dominance_bars(
    ax: plt.Axes,
    prop: pd.DataFrame,
    meta: pd.DataFrame,
    dom_call: pd.DataFrame,
    *,
    panel_label: str = "B",
) -> None:
    y = np.arange(prop.shape[0])
    draw_patient_bands(ax, meta)
    draw_site_strip(ax, meta, -0.065)
    left = np.zeros(prop.shape[0])
    for state in STATE_ORDER:
        vals = prop[state].to_numpy(dtype=float)
        ax.barh(
            y,
            vals,
            left=left,
            color=STATE_RGB[state],
            edgecolor="white",
            linewidth=1.0,
            height=0.68,
            label=state,
            zorder=3,
        )
        for i, val in enumerate(vals):
            if val >= 0.085:
                ax.text(
                    left[i] + val / 2,
                    i,
                    f"{val * 100:.0f}%",
                    ha="center",
                    va="center",
                    fontsize=7.7,
                    color="white",
                    fontweight="bold",
                    zorder=4,
                )
        left += vals

    call = dom_call.set_index("sample").loc[prop.index]
    for y_i, (_, row) in enumerate(call.iterrows()):
        state = row["dominant_state"]
        pct = float(row["dominant_state_proportion"])
        ax.text(1.018, y_i, f"{state} {pct:.0%}", ha="left", va="center", fontsize=8.0, color="#2b3036", fontweight="bold")

    ax.axvline(0.5, color="#2b3036", linewidth=0.9, linestyle=(0, (3, 3)), alpha=0.6, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(prop.index.tolist(), fontsize=8.2)
    ax.invert_yaxis()
    ax.set_xlim(-0.095, 1.10)
    ax.set_xticks(np.linspace(0, 1, 6))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.0%}"))
    ax.set_xlabel("Proportion of QC spots")
    ax.set_title(
        f"{panel_label}. Dominant mechanical-state proportion per section",
        loc="left",
        fontsize=12.2,
        fontweight="bold",
        pad=8,
    )
    ax.grid(axis="x", color="#e3e7eb", linewidth=0.8, zorder=1)
    ax.legend(title="", frameon=False, ncol=3, loc="upper right", bbox_to_anchor=(0.995, 0.995), handlelength=1.25, columnspacing=1.0)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color("#cbd2d9")
    ax.tick_params(axis="y", length=0)


def draw_hms_dominance_trajectory(ax: plt.Axes, prop: pd.DataFrame, meta: pd.DataFrame) -> None:
    plot_df = meta.join(prop[STATE_ORDER]).reset_index().rename(columns={"index": "sample"})
    plot_df["site_rank"] = plot_df["site_code"].map(SITE_CODE_ORDER)
    patient_colors = {1: "#3a6ea5", 2: "#c44900", 3: "#6a994e", 4: "#8a5fbf"}

    for patient, sub in plot_df.groupby("patient", sort=True):
        sub = sub.sort_values("site_rank")
        color = patient_colors.get(int(patient), "#4b5563")
        ax.plot(
            sub["site_rank"],
            sub["HMS"],
            color=color,
            linewidth=2.2,
            alpha=0.86,
            marker="o",
            markersize=7,
            markeredgecolor="white",
            markeredgewidth=1.0,
            label=f"Patient {patient}",
            zorder=3,
        )
        for _, row in sub.iterrows():
            ax.text(
                row["site_rank"],
                row["HMS"] + 0.035,
                row["sample"].replace("HCC-", ""),
                ha="center",
                va="bottom",
                fontsize=7.7,
                color=color,
                fontweight="bold",
            )

    ax.fill_between([-0.15, 2.15], 0.5, 1.0, color="#fff3f3", alpha=0.9, zorder=0)
    ax.axhline(0.5, color="#cc3a45", linewidth=1.1, linestyle=(0, (4, 3)), alpha=0.75)
    ax.set_xlim(-0.18, 2.18)
    ax.set_ylim(0, 1.05)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels([SITE_CODE_LABELS[s] for s in ["N", "L", "T"]], fontsize=9)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.0%}"))
    ax.set_ylabel("HMS-dominant spot proportion")
    ax.set_title("C. Patient-wise HMS dominance trajectory", loc="left", fontsize=12.2, fontweight="bold", pad=8)
    ax.grid(axis="y", color="#e3e7eb", linewidth=0.8)
    ax.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.52, -0.17), fontsize=8)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#cbd2d9")
    ax.spines["bottom"].set_color("#cbd2d9")


def draw_abundance_dominance_summary(spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    abund, prop, dom_call = make_quant_tables(spot, summary)
    meta = sample_meta(summary)

    fig = plt.figure(figsize=(15.8, 9.2), constrained_layout=False)
    gs = fig.add_gridspec(
        2,
        2,
        left=0.055,
        right=0.975,
        bottom=0.075,
        top=0.90,
        width_ratios=[0.88, 1.20],
        height_ratios=[1.0, 0.72],
        wspace=0.18,
        hspace=0.24,
    )

    ax1 = fig.add_subplot(gs[:, 0])
    draw_abundance_bubble_matrix(ax1, abund, meta)
    ax2 = fig.add_subplot(gs[0, 1])
    draw_dominance_bars(ax2, prop, meta, dom_call)
    ax3 = fig.add_subplot(gs[1, 1])
    draw_hms_dominance_trajectory(ax3, prop, meta)

    fig.suptitle("Block10. Twelve-section fibroblast mechanical-state quantification", fontsize=15.4, fontweight="bold", y=0.982)
    fig.savefig(FIGURES_DIR / "Block10_cell2location_abundance_dominance_summary.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_abundance_dominance_summary.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)

    fig_a = plt.figure(figsize=(7.2, 8.5), constrained_layout=False)
    ax_a = fig_a.add_axes([0.19, 0.08, 0.76, 0.84])
    draw_abundance_bubble_matrix(ax_a, abund, meta)
    fig_a.savefig(FIGURES_DIR / "Block10_HMS_MMS_LMS_abundance_12section_quantification.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_a.savefig(FIGURES_DIR / "Block10_HMS_MMS_LMS_abundance_12section_quantification.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_a)

    fig_b = plt.figure(figsize=(10.2, 7.9), constrained_layout=False)
    ax_b = fig_b.add_axes([0.14, 0.10, 0.79, 0.80])
    draw_dominance_bars(ax_b, prop, meta, dom_call)
    fig_b.savefig(FIGURES_DIR / "Block10_dominant_state_proportion_12section.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_b.savefig(FIGURES_DIR / "Block10_dominant_state_proportion_12section.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_b)


def save_individual_panels(spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    abund, prop, dom_call = make_quant_tables(spot, summary)
    meta = sample_meta(summary)

    fig_a = plt.figure(figsize=(10.8, 13.2), constrained_layout=False)
    gs_a = fig_a.add_gridspec(1, 1, left=0.035, right=0.985, bottom=0.035, top=0.955)
    draw_atlas(fig_a, gs_a[0, 0], spot, summary)
    fig_a.savefig(FIGURES_DIR / "Block10_panel_A_state_enrichment_atlas.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_a.savefig(FIGURES_DIR / "Block10_panel_A_state_enrichment_atlas.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_a)

    fig_b = plt.figure(figsize=(9.8, 3.6), constrained_layout=False)
    gs_b = fig_b.add_gridspec(1, 1, left=0.035, right=0.955, bottom=0.04, top=0.86)
    draw_triptych(fig_b, gs_b[0, 0], spot, summary)
    fig_b.savefig(FIGURES_DIR / "Block10_panel_B_representative_tumor_state_abundance.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_b.savefig(FIGURES_DIR / "Block10_panel_B_representative_tumor_state_abundance.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_b)

    fig_c = plt.figure(figsize=(7.2, 8.5), constrained_layout=False)
    ax_c = fig_c.add_axes([0.19, 0.08, 0.76, 0.84])
    draw_abundance_bubble_matrix(ax_c, abund, meta, panel_label="C")
    fig_c.savefig(FIGURES_DIR / "Block10_panel_C_HMS_MMS_LMS_abundance_quantification.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_c.savefig(FIGURES_DIR / "Block10_panel_C_HMS_MMS_LMS_abundance_quantification.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_c)

    fig_d = plt.figure(figsize=(10.2, 7.9), constrained_layout=False)
    ax_d = fig_d.add_axes([0.14, 0.10, 0.79, 0.80])
    draw_dominance_bars(ax_d, prop, meta, dom_call, panel_label="D")
    fig_d.savefig(FIGURES_DIR / "Block10_panel_D_dominant_state_proportion.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_d.savefig(FIGURES_DIR / "Block10_panel_D_dominant_state_proportion.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_d)

    fig_e = plt.figure(figsize=(8.4, 4.4), constrained_layout=False)
    ax_e = fig_e.add_axes([0.10, 0.20, 0.86, 0.68])
    draw_hms_dominance_trajectory(ax_e, prop, meta)
    fig_e.savefig(FIGURES_DIR / "Block10_panel_E_HMS_dominance_trajectory.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig_e.savefig(FIGURES_DIR / "Block10_panel_E_HMS_dominance_trajectory.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig_e)


def draw_integrated_master_figure(spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    abund, prop, dom_call = make_quant_tables(spot, summary)
    meta = sample_meta(summary)

    fig = plt.figure(figsize=(22.5, 13.6), constrained_layout=False)
    outer = fig.add_gridspec(
        2,
        2,
        left=0.025,
        right=0.985,
        bottom=0.055,
        top=0.91,
        width_ratios=[1.06, 1.18],
        height_ratios=[1.0, 1.03],
        wspace=0.12,
        hspace=0.24,
    )

    draw_atlas(fig, outer[:, 0], spot, summary)
    ax_abund = fig.add_subplot(outer[0, 1])
    draw_abundance_bubble_matrix(ax_abund, abund, meta, panel_label="B")
    ax_dom = fig.add_subplot(outer[1, 1])
    draw_dominance_bars(ax_dom, prop, meta, dom_call, panel_label="C")

    fig.suptitle(
        "Block10. Spatial mapping and quantitative summaries of fibroblast mechanical states",
        fontsize=17.2,
        fontweight="bold",
        y=0.985,
    )
    fig.savefig(FIGURES_DIR / "Block10_cell2location_master_figure.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_master_figure.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def draw_main_text_figure(spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    """Main-text composite: spatial localization plus two quantitative summaries."""
    abund, prop, dom_call = make_quant_tables(spot, summary)
    meta = sample_meta(summary)

    fig = plt.figure(figsize=(18.2, 11.8), constrained_layout=False)
    outer = fig.add_gridspec(
        2,
        2,
        left=0.035,
        right=0.985,
        bottom=0.075,
        top=0.91,
        width_ratios=[1.10, 1.04],
        height_ratios=[1.03, 0.97],
        wspace=0.13,
        hspace=0.26,
    )

    draw_atlas(fig, outer[0, 0], spot, summary)
    draw_triptych(fig, outer[0, 1], spot, summary)

    ax_abund = fig.add_subplot(outer[1, 0])
    draw_abundance_bubble_matrix(ax_abund, abund, meta, panel_label="C")
    ax_dom = fig.add_subplot(outer[1, 1])
    draw_dominance_bars(ax_dom, prop, meta, dom_call, panel_label="D")

    fig.suptitle(
        "Block10. Spatial localization and quantitative mapping of fibroblast mechanical states",
        fontsize=16.4,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.035,
        0.032,
        "cell2location maps scRNA-defined HMS/MMS/LMS fibroblast states to 12 HRA000437 Visium sections; "
        "abundance is summarized per section and dominant state is called by spot-level maximum abundance.",
        fontsize=8.7,
        color="#4b5563",
        ha="left",
        va="center",
    )
    fig.savefig(FIGURES_DIR / "Block10_main_text_composite_figure.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_main_text_composite_figure.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_summary_txt(spot: pd.DataFrame, summary: pd.DataFrame) -> None:
    prop = dominant_state_proportions(spot, summary)
    dom_counts = prop.idxmax(axis=1).value_counts().reindex(STATE_ORDER, fill_value=0)
    total_spots = int(summary["spots"].sum())
    tumor_summary = summary.loc[summary["site"].eq("Tumor")]
    top_tumor = tumor_summary.sort_values("hms_mean_abundance", ascending=False).iloc[0]
    lines = [
        "block\t10_sc_spatial_joint_analysis",
        "required_method\tcell2location mapping of current scRNA-defined cell classes/states onto all HRA000437 Visium sections",
        f"status\tcompleted",
        f"run_name\t{RUN_NAME}",
        f"n_samples\t{summary['sample'].nunique()}",
        f"n_qc_spots\t{total_spots}",
        f"reference_states\t{','.join(STATE_COLS.values())}",
        "niche_quantification\tHMS/MMS/LMS abundance summarized per spot, sample, and local spatial niche",
        f"cell2location_epochs\t{int(summary['max_epochs'].max())}",
        f"posterior_samples\t{int(summary['posterior_samples'].max())}",
        f"dominant_state_sample_counts\t" + ",".join(f"{state}:{int(dom_counts[state])}" for state in STATE_ORDER),
        f"top_tumor_HMS_sample\t{top_tumor['sample']}",
        f"top_tumor_HMS_mean_abundance\t{float(top_tumor['hms_mean_abundance']):.6f}",
        f"master_figure\t{FIGURES_DIR / 'Block10_cell2location_master_figure.png'}",
        "individual_panels\tBlock10_panel_A_state_enrichment_atlas.png; Block10_panel_B_representative_tumor_state_abundance.png; Block10_panel_C_HMS_MMS_LMS_abundance_quantification.png; Block10_panel_D_dominant_state_proportion.png; Block10_panel_E_HMS_dominance_trajectory.png; per-sample *_cell2location_spatial_mapping.png",
    ]
    (RESULTS_DIR / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    spot, summary = read_tables()
    sns.set_theme(style="white", context="paper")
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.dpi": 160})

    fig = plt.figure(figsize=(18.2, 10.4), constrained_layout=False)
    outer = fig.add_gridspec(
        2,
        2,
        left=0.025,
        right=0.985,
        bottom=0.045,
        top=0.905,
        width_ratios=[1.08, 1.0],
        height_ratios=[1.0, 1.02],
        wspace=0.055,
        hspace=0.21,
    )

    draw_atlas(fig, outer[:, 0], spot, summary)
    sample = draw_triptych(fig, outer[0, 1], spot, summary)
    draw_composite(fig, outer[1, 1], spot, sample)

    fig.suptitle(
        "Block10. Spatial mapping of scRNA-defined fibroblast mechanical states by cell2location",
        fontsize=16,
        fontweight="bold",
        y=0.985,
    )

    fig.savefig(FIGURES_DIR / "Block10_cell2location_publication_figure.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "Block10_cell2location_publication_figure.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)

    summary_fig = plt.figure(figsize=(12.5, 5.7), constrained_layout=False)
    summary_gs = summary_fig.add_gridspec(
        1,
        2,
        left=0.055,
        right=0.985,
        bottom=0.11,
        top=0.78,
        width_ratios=[1.35, 0.82],
        wspace=0.24,
    )
    draw_tumor_balance(summary_fig, summary_gs[0, 0], spot, summary)
    draw_sample_matrix(summary_fig, summary_gs[0, 1], summary)
    summary_fig.suptitle("Block10 quantitative spatial summaries", fontsize=13.5, fontweight="bold", y=0.985)
    summary_fig.savefig(FIGURES_DIR / "Block10_cell2location_quantitative_summary.png", dpi=300, bbox_inches="tight", facecolor="white")
    summary_fig.savefig(FIGURES_DIR / "Block10_cell2location_quantitative_summary.pdf", bbox_inches="tight", facecolor="white")
    plt.close(summary_fig)
    draw_abundance_dominance_summary(spot, summary)
    draw_integrated_master_figure(spot, summary)
    draw_main_text_figure(spot, summary)
    save_individual_panels(spot, summary)
    write_summary_txt(spot, summary)


if __name__ == "__main__":
    main()
