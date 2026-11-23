#!/usr/bin/env python3
from __future__ import annotations

import shutil
import os
import sys
from pathlib import Path


def find_project_root() -> Path:
    starts = [Path.cwd(), Path(__file__).resolve()]
    for start in starts:
        cur = start if start.is_dir() else start.parent
        while True:
            if (cur / "analysis").is_dir() and (cur / "data").is_dir():
                return cur
            if cur.parent == cur:
                break
            cur = cur.parent
    raise RuntimeError("Cannot locate project root.")


PROJECT_ROOT = find_project_root()
PYTHON_CANDIDATES = []
if os.environ.get("BLOCK16_PYTHON", "").strip():
    PYTHON_CANDIDATES.append(Path(os.environ["BLOCK16_PYTHON"]))
PYTHON_CANDIDATES.extend(
    [
        PROJECT_ROOT / "venv" / "bin" / "python",
        PROJECT_ROOT / ".envs" / "block16" / "bin" / "python",
    ]
)
ENV_PYTHON = next((p for p in PYTHON_CANDIDATES if p.is_file()), None)
if ENV_PYTHON is not None and Path(sys.executable) != ENV_PYTHON and os.environ.get("BLOCK16_NO_REEXEC") != "1":
    os.execv(str(ENV_PYTHON), [str(ENV_PYTHON), str(Path(__file__).resolve()), *sys.argv[1:]])

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

OUT_DIR = PROJECT_ROOT / "results" / "block16_published_model_comparison"
DATA_DIR = OUT_DIR / "data"
FIG_DIR = OUT_DIR / "figures"
CODE_DIR = OUT_DIR / "code"
BLOCK15_BEST = PROJECT_ROOT / "results" / "block15_101_machine_learning" / "data" / "block15_best_model.tsv"
BLOCK15_SUMMARY = PROJECT_ROOT / "results" / "block15_101_machine_learning" / "summary.txt"

SOURCE_TITLE = (
    "Novel prognostic signature for hepatocellular carcinoma using a comprehensive "
    "machine learning framework to predict prognosis and guide treatment"
)
SOURCE_URL = "https://www.frontiersin.org/articles/10.3389/fimmu.2024.1454977/full"


LITERATURE_ROWS = [
    ("HPRGs", "HPRGs", "HCC prognosis-related", 0.709, 0.703),
    ("ARGs", "ARGs", "Anoikis-related", 0.691, 0.560),
    ("LMRGs", "LMRGs", "Lactic acid metabolism-related", 0.663, 0.544),
    ("CRGs", "CRGs", "Cuproptosis-related", 0.646, 0.504),
    ("EMTRGs", "EMTRGs", "EMT-related", 0.689, 0.577),
    ("FMRGs", "FMRGs", "Fatty acid metabolism-related", 0.671, 0.556),
    ("CFGs", "CFGs", "Cancer-associated fibroblast", 0.496, 0.502),
    ("NRGs", "NRGs", "Necroptosis-related", 0.676, 0.523),
    ("RRGs", "RRGs", "Inflammatory response-related", 0.634, 0.573),
    ("IRGs", "IRGs", "Immunotherapy-related", 0.667, 0.522),
]


def parse_summary(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "\t" not in line:
            continue
        key, value = line.split("\t", 1)
        values[key.strip()] = value.strip()
    return values


def reset_output_dirs() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for path in (DATA_DIR, FIG_DIR):
        if path.exists():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)
    CODE_DIR.mkdir(parents=True, exist_ok=True)


def build_reference_table() -> pd.DataFrame:
    if not BLOCK15_BEST.exists():
        raise FileNotFoundError(f"Block15 best-model table not found: {BLOCK15_BEST}")
    if not BLOCK15_SUMMARY.exists():
        raise FileNotFoundError(f"Block15 summary not found: {BLOCK15_SUMMARY}")

    best = pd.read_csv(BLOCK15_BEST, sep="\t").iloc[0]
    summary = parse_summary(BLOCK15_SUMMARY)
    validation_cols = [c for c in ["gse76427_cindex", "gse14520_cindex"] if c in best.index]
    validation_col = validation_cols[0] if validation_cols else None
    validation_cohort = validation_col.replace("_cindex", "").upper() if validation_col else "not_available"
    validation_value = float(best[validation_col]) if validation_col else pd.NA

    rows = []
    for code, label, group, tcga_c, val_c in LITERATURE_ROWS:
        rows.append(
            {
                "signature_code": code,
                "signature_label": label,
                "signature_group": group,
                "tcga_lihc_cindex": tcga_c,
                "published_validation_cindex": val_c,
                "published_validation_cohort": "LIRI-JP",
                "comparison_scope": "direct_tcga_only",
                "source_type": "literature",
                "source_title": SOURCE_TITLE,
                "source_url": SOURCE_URL,
                "notes": (
                    "Published TCGA-LIHC and LIRI-JP C-index values transcribed from Figure 4I-J of the cited "
                    "HCC machine-learning signature study. Only TCGA-LIHC is used for direct ranking against "
                    "this study because the local validation cohort is not LIRI-JP and model coefficients for "
                    "re-scoring local validation samples were not available in the project files."
                ),
                "model_id": "",
                "selected_genes": "",
            }
        )

    rows.append(
        {
            "signature_code": "ThisStudy",
            "signature_label": "Mechanical-ML (this study)",
            "signature_group": "Mechanobiology-related",
            "tcga_lihc_cindex": float(best["tcga_cv_cindex"]),
            "published_validation_cindex": pd.NA,
            "published_validation_cohort": "not_applicable",
            "comparison_scope": "direct_tcga_only",
            "source_type": "this_study",
            "source_title": "Block 15 101 machine-learning prognostic model",
            "source_url": str(PROJECT_ROOT / "results" / "block15_101_machine_learning"),
            "notes": (
                "Current-project values read directly from Block 15. "
                "TCGA-LIHC uses 10-fold cross-validated C-index. "
                f"The Block 15 {validation_cohort} C-index is retained in summary metadata but is not ranked against "
                "published LIRI-JP validation C-index values because the validation cohorts differ."
            ),
            "model_id": str(best["model_id"]),
            "selected_genes": str(best["selected_genes"]),
            "this_study_validation_cohort": validation_cohort,
            "this_study_validation_cindex_not_ranked": validation_value,
        }
    )

    out = pd.DataFrame(rows)
    out["block15_final_features"] = summary.get("final_features", "")
    return out


def rank_table(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["tcga_rank_desc"] = out["tcga_lihc_cindex"].rank(ascending=False, method="min").astype(int)
    out["validation_rank_desc"] = pd.NA
    out["mean_cindex"] = pd.NA
    out["mean_rank_desc"] = pd.NA
    return out.sort_values(["tcga_rank_desc", "signature_code"]).reset_index(drop=True)


def short_label(label: str) -> str:
    return "Mech-ML" if "this study" in label else label


BAR_PALETTE = [
    "#EF4A4A",
    "#F5B04D",
    "#D6E95D",
    "#8CCB58",
    "#91CB83",
    "#87CFD8",
    "#5F8EC3",
    "#6679B9",
    "#9E72B0",
    "#E553A4",
    "#3A3A3A",
]


def ordered_for_reference_style(df: pd.DataFrame, include_this_study: bool) -> pd.DataFrame:
    order = [row[0] for row in LITERATURE_ROWS]
    if include_this_study:
        order.append("ThisStudy")
    out = df.copy()
    out["_plot_order"] = out["signature_code"].map({code: i for i, code in enumerate(order)})
    return out.sort_values(["_plot_order", "signature_code"]).drop(columns="_plot_order").reset_index(drop=True)


def plot_panel(ax, df: pd.DataFrame, value_col: str, panel: str) -> None:
    plot_df = df.reset_index(drop=True)
    colors = [BAR_PALETTE[i % len(BAR_PALETTE)] for i in range(plot_df.shape[0])]
    edges = ["#202020" for _ in range(plot_df.shape[0])]

    bars = ax.bar(
        range(plot_df.shape[0]),
        plot_df[value_col],
        color=colors,
        edgecolor=edges,
        linewidth=1.35,
        width=0.70,
        zorder=2,
    )

    for bar, (_, row) in zip(bars, plot_df.iterrows()):
        value = row[value_col]
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            value + 0.010,
            f"{value:.3f}",
            ha="center",
            va="bottom",
            fontsize=6.8,
            fontweight="bold",
            color="#222222",
        )

    ax.set_xticks(range(plot_df.shape[0]))
    ax.set_xticklabels([short_label(x) for x in plot_df["signature_label"]], rotation=50, ha="right", fontsize=7.2)
    for tick, source_type in zip(ax.get_xticklabels(), plot_df["source_type"]):
        if source_type == "this_study":
            tick.set_fontweight("bold")

    ax.set_xlim(-0.6, plot_df.shape[0] - 0.4)
    ax.set_ylim(-0.045, 0.80)
    ax.set_yticks([0, 0.25, 0.50, 0.75])
    ax.set_yticklabels(["0.00", "0.25", "0.50", "0.75"], fontsize=7.2)
    ax.set_ylabel("C-index", fontsize=8.0, fontweight="bold", family="serif")
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.35)
    ax.spines["bottom"].set_linewidth(1.35)
    ax.tick_params(axis="both", width=1.15, length=3.0, colors="#222222")
    ax.text(-0.11, 1.02, panel, transform=ax.transAxes, fontsize=10.2, fontweight="bold", family="serif", va="top")


def plot_figure(ranked: pd.DataFrame) -> None:
    sns.set_theme(style="white")
    plt.rcParams.update({"font.family": "serif", "axes.unicode_minus": False})
    fig, axes = plt.subplots(1, 2, figsize=(8.9, 3.3), facecolor="white")

    tcga_df = ordered_for_reference_style(ranked, include_this_study=True)
    lirijp = ordered_for_reference_style(ranked.loc[ranked["source_type"] == "literature"].copy(), include_this_study=False)
    plot_panel(axes[0], tcga_df, "tcga_lihc_cindex", "I")
    plot_panel(axes[1], lirijp, "published_validation_cindex", "J")
    fig.subplots_adjust(top=0.95, bottom=0.27, left=0.075, right=0.99, wspace=0.16)

    fig.savefig(FIG_DIR / "Block16_published_model_comparison_barplot.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block16_published_model_comparison_barplot.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)

    for panel_name, df_plot, value_col, panel_label in [
        ("Block16_panel_I_TCGA_published_model_cindex", tcga_df, "tcga_lihc_cindex", "I"),
        ("Block16_panel_J_literature_validation_cindex_context", lirijp, "published_validation_cindex", "J"),
    ]:
        fig_single, ax = plt.subplots(figsize=(4.9, 3.3), facecolor="white")
        plot_panel(ax, df_plot, value_col, panel_label)
        fig_single.subplots_adjust(top=0.95, bottom=0.28, left=0.13, right=0.99)
        fig_single.savefig(FIG_DIR / f"{panel_name}.png", dpi=320, bbox_inches="tight", facecolor="white")
        fig_single.savefig(FIG_DIR / f"{panel_name}.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig_single)


def write_summary(ranked: pd.DataFrame) -> None:
    this_row = ranked.loc[ranked["source_type"] == "this_study"].iloc[0]
    best_tcga = ranked.sort_values("tcga_lihc_cindex", ascending=False).iloc[0]
    best_lirijp = ranked.loc[ranked["source_type"] == "literature"].sort_values("published_validation_cindex", ascending=False).iloc[0]

    lines = [
        f"this_study_model_id\t{this_row['model_id']}",
        f"this_study_genes\t{this_row['selected_genes']}",
        f"tcga_lihc_cindex\t{this_row['tcga_lihc_cindex']:.6f}",
        f"{str(this_row['this_study_validation_cohort']).lower()}_cindex_not_ranked\t{float(this_row['this_study_validation_cindex_not_ranked']):.6f}",
        f"validation_cindex_rank\tNA_not_ranked_because_published_values_use_LIRI-JP_and_this_study_uses_{this_row['this_study_validation_cohort']}",
        "mean_cindex\tNA_not_calculated_for_mixed_validation_cohorts",
        f"tcga_rank_desc\t{int(this_row['tcga_rank_desc'])} / {ranked.shape[0]}",
        "validation_rank_desc\tNA",
        "mean_rank_desc\tNA",
        f"best_tcga_model\t{best_tcga['signature_label']}",
        f"best_tcga_cindex\t{best_tcga['tcga_lihc_cindex']:.6f}",
        f"best_lirijp_literature_reference_model\t{best_lirijp['signature_label']}",
        f"best_lirijp_literature_reference_cindex\t{best_lirijp['published_validation_cindex']:.6f}",
        "published_benchmark_source_count\t1",
        "master_figure\tfigures/Block16_published_model_comparison_barplot.png",
        "individual_panels\tBlock16_panel_I_TCGA_published_model_cindex.png; Block16_panel_J_literature_validation_cindex_context.png",
    ]
    (OUT_DIR / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = [
        "# Block 16: published-model C-index comparison",
        "",
        "Method implemented:",
        "- The current Block 15 prognostic model was compared with published HCC prognostic signatures by C-index.",
        "- Current-study values were read directly from the updated Block 15 output.",
        "- TCGA-LIHC uses the Block 15 cross-validated C-index and is the direct published-model ranking panel.",
        f"- The Block 15 {this_row['this_study_validation_cohort']} C-index is retained as metadata only and is not ranked against published LIRI-JP validation values.",
        "",
        "Important comparison note:",
        "- Published signature C-index values are reference values from one cited HCC machine-learning paper.",
        f"- Their validation cohort is LIRI-JP, while this study's available Block 15 validation result is {this_row['this_study_validation_cohort']}.",
        "- Therefore, the old cross-cohort validation ranking was removed; LIRI-JP values are shown only as literature context.",
        f"- Re-scoring the published signatures on {this_row['this_study_validation_cohort']} would require the original published model coefficients, which were not present in the local project files.",
        "",
        f"- This-study model: {this_row['model_id']}",
        f"- This-study prognostic genes: {this_row['selected_genes']}",
        f"- TCGA-LIHC C-index: {this_row['tcga_lihc_cindex']:.4f}",
        f"- {this_row['this_study_validation_cohort']} C-index, not ranked in Block 16: {float(this_row['this_study_validation_cindex_not_ranked']):.4f}",
        f"- TCGA-LIHC rank: {int(this_row['tcga_rank_desc'])}/{ranked.shape[0]}",
        "- Validation rank: NA, mixed validation cohorts not ranked",
        "- Mean rank: NA, mixed validation cohorts not averaged",
        "",
        "Main outputs:",
        "- figures/Block16_published_model_comparison_barplot.png",
        "- figures/Block16_published_model_comparison_barplot.pdf",
        "- figures/Block16_panel_I_TCGA_published_model_cindex.png",
        "- figures/Block16_panel_J_literature_validation_cindex_context.png",
        "- data/block16_published_model_cindex_reference.tsv",
        "- data/block16_ranked_cindex_reference.tsv",
        "- data/block16_lirijp_literature_validation_reference.tsv",
        "",
        f"Literature source: {SOURCE_TITLE}",
        f"Source URL: {SOURCE_URL}",
    ]
    (OUT_DIR / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")


def main() -> None:
    reset_output_dirs()
    reference = build_reference_table()
    ranked = rank_table(reference)
    reference.to_csv(DATA_DIR / "block16_published_model_cindex_reference.tsv", sep="\t", index=False)
    ranked.to_csv(DATA_DIR / "block16_ranked_cindex_reference.tsv", sep="\t", index=False)
    ranked.to_csv(DATA_DIR / "block16_model_comparison.tsv", sep="\t", index=False)
    ranked.loc[ranked["source_type"] == "literature", [
        "signature_code",
        "signature_label",
        "signature_group",
        "published_validation_cohort",
        "published_validation_cindex",
        "source_title",
        "source_url",
        "notes",
    ]].to_csv(DATA_DIR / "block16_lirijp_literature_validation_reference.tsv", sep="\t", index=False)
    plot_figure(ranked)
    write_summary(ranked)
    code_copy_path = CODE_DIR / Path(__file__).name
    if Path(__file__).resolve() != code_copy_path.resolve():
        shutil.copy2(Path(__file__), code_copy_path)
    print(f"Block16 complete: outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
