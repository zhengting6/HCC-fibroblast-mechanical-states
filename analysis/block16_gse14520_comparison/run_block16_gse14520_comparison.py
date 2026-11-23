#!/usr/bin/env python3
"""Block16 GSE14520 comparison: 3 models validated on the same GSE14520 cohort."""

from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

PROJECT_ROOT = Path(".")
OUT_DIR = PROJECT_ROOT / "results" / "block16_gse14520_comparison"
DATA_DIR = OUT_DIR / "data"
FIG_DIR = OUT_DIR / "figures"
CODE_DIR = OUT_DIR / "code"
BLOCK15_BEST = PROJECT_ROOT / "results" / "block15_101_machine_learning" / "data" / "block15_best_model.tsv"
BLOCK15_SUMMARY = PROJECT_ROOT / "results" / "block15_101_machine_learning" / "summary.txt"

# Models with TCGA + GSE14520 C-index from published papers
GSE14520_MODELS = [
    {
        "signature_code": "eRGs",
        "signature_label": "eRGs (enhancer RNAs)",
        "signature_group": "Enhancer RNA-regulated",
        "tcga_cindex": 0.70,
        "gse14520_cindex": 0.68,
        "n_genes": 10,
        "genes": "SSRP1,SSB,IGFBP4,SUOX,RDH16,G6PC,AKR1C3,NUP205,ADAMTS5,RRAGD",
        "pmid": "35646665",
        "journal": "Front Genet 2022",
        "notes": "C-index values from main text. 10-gene Lasso-Cox signature validated on GSE14520.",
    },
    {
        "signature_code": "12gene",
        "signature_label": "12-gene signature",
        "signature_group": "Multi-gene prognostic",
        "tcga_cindex": 0.653,
        "gse14520_cindex": 0.614,
        "n_genes": 12,
        "genes": "ANXA10,CYP2C9,LCAT,LECT2,RDH16,LAPTM4B,KIF20A,SPP1,MAGEA6,TPX2,HMMR,TTK",
        "pmid": "32460881",
        "journal": "Cancer Cell Int 2020",
        "notes": "C-index values from main text Table. 12-gene signature with GSE14520 external validation.",
    },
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
    for path in (DATA_DIR, FIG_DIR, CODE_DIR):
        if path.exists():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)


def build_comparison_table() -> pd.DataFrame:
    if not BLOCK15_BEST.exists():
        raise FileNotFoundError(f"Block15 best-model table not found: {BLOCK15_BEST}")
    if not BLOCK15_SUMMARY.exists():
        raise FileNotFoundError(f"Block15 summary not found: {BLOCK15_SUMMARY}")

    best = pd.read_csv(BLOCK15_BEST, sep="\t").iloc[0]
    summary = parse_summary(BLOCK15_SUMMARY)
    this_tcga_cv = float(best["tcga_cv_cindex"])
    this_gse14520 = float(best["gse14520_cindex"])
    this_genes = summary.get("final_features", summary.get("prognostic_genes", ""))

    rows = []
    for m in GSE14520_MODELS:
        rows.append(
            {
                "signature_code": m["signature_code"],
                "signature_label": m["signature_label"],
                "signature_group": m["signature_group"],
                "tcga_lihc_cindex": m["tcga_cindex"],
                "gse14520_cindex": m["gse14520_cindex"],
                "mean_cindex": round((m["tcga_cindex"] + m["gse14520_cindex"]) / 2, 4),
                "n_genes": m["n_genes"],
                "genes": m["genes"],
                "pmid": m["pmid"],
                "journal": m["journal"],
                "source_type": "literature",
                "notes": m["notes"],
            }
        )

    rows.append(
        {
            "signature_code": "ThisStudy",
            "signature_label": "Mechanical-ML (this study)",
            "signature_group": "Mechanobiology-related",
            "tcga_lihc_cindex": this_tcga_cv,
            "gse14520_cindex": this_gse14520,
            "mean_cindex": round((this_tcga_cv + this_gse14520) / 2, 4),
            "n_genes": len(this_genes.split(",")) if this_genes else 4,
            "genes": this_genes,
            "pmid": "",
            "journal": "This study",
            "source_type": "this_study",
            "notes": f"Block15 best model: {best['model_id']}. TCGA uses 10-fold CV C-index; GSE14520 is external validation.",
        }
    )

    return pd.DataFrame(rows)


def rank_table(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["tcga_rank"] = out["tcga_lihc_cindex"].rank(ascending=False, method="min").astype(int)
    out["gse14520_rank"] = out["gse14520_cindex"].rank(ascending=False, method="min").astype(int)
    out["mean_rank"] = out["mean_cindex"].rank(ascending=False, method="min").astype(int)
    return out.sort_values("mean_cindex", ascending=False).reset_index(drop=True)


BAR_COLORS = {
    "this_study": "#EF4A4A",
    "literature": "#5F8EC3",
}


def plot_figure(ranked: pd.DataFrame) -> None:
    sns.set_theme(style="white")
    plt.rcParams.update({"font.family": "serif", "axes.unicode_minus": False})
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.5), facecolor="white")

    for ax, col, panel_label in [
        (axes[0], "tcga_lihc_cindex", "A. TCGA-LIHC"),
        (axes[1], "gse14520_cindex", "B. GSE14520"),
        (axes[2], "mean_cindex", "C. Mean"),
    ]:
        df_plot = ranked.sort_values(col, ascending=False).reset_index(drop=True)
        colors = [BAR_COLORS.get(t, "#5F8EC3") for t in df_plot["source_type"]]
        bars = ax.bar(range(len(df_plot)), df_plot[col], color=colors, edgecolor="#202020", linewidth=1.35, width=0.65, zorder=2)

        for bar, (_, row) in zip(bars, df_plot.iterrows()):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.012,
                f"{row[col]:.3f}",
                ha="center", va="bottom", fontsize=10, fontweight="bold", color="#222222",
            )

        labels = []
        for _, row in df_plot.iterrows():
            label = row["signature_label"]
            if row["source_type"] == "this_study":
                label = f"★ {label}"
            labels.append(label)

        ax.set_xticks(range(len(df_plot)))
        ax.set_xticklabels(labels, rotation=25, ha="right", fontsize=8.5)
        ax.set_ylabel("C-index", fontsize=10, fontweight="bold")
        ax.set_ylim(0, 0.82)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_title(panel_label, fontsize=13, fontweight="bold", loc="left")

    fig.suptitle("Block16 (GSE14520): Published-model C-index comparison on shared validation cohort",
                 fontsize=15, fontweight="bold", y=1.02)
    fig.tight_layout()

    fig.savefig(FIG_DIR / "Block16_gse14520_comparison_barplot.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block16_gse14520_comparison_barplot.pdf", dpi=320, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_outputs(ranked: pd.DataFrame) -> None:
    ranked.to_csv(DATA_DIR / "block16_gse14520_model_comparison.tsv", sep="\t", index=False)

    this_row = ranked.loc[ranked["source_type"] == "this_study"].iloc[0]

    lines = [
        f"this_study_model_id\t{this_row['signature_code']}",
        f"this_study_genes\t{this_row['genes']}",
        f"tcga_lihc_cindex\t{this_row['tcga_lihc_cindex']:.6f}",
        f"gse14520_cindex\t{this_row['gse14520_cindex']:.6f}",
        f"mean_cindex\t{this_row['mean_cindex']:.6f}",
        f"tcga_rank\t{int(this_row['tcga_rank'])} / {ranked.shape[0]}",
        f"gse14520_rank\t{int(this_row['gse14520_rank'])} / {ranked.shape[0]}",
        f"mean_rank\t{int(this_row['mean_rank'])} / {ranked.shape[0]}",
        f"n_comparison_models\t{ranked.shape[0]}",
        "validation_cohort\tGSE14520 (shared)",
    ]
    (OUT_DIR / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = [
        "# Block16 GSE14520 Comparison (Pilot)",
        "",
        "This is a pilot comparison using published HCC prognostic models with C-index on GSE14520.",
        "All models share the same validation cohort (GSE14520), enabling direct ranking.",
        "",
        "## Models",
    ]
    for _, row in ranked.iterrows():
        readme.append(f"- **{row['signature_label']}**: {row['n_genes']} genes, "
                      f"TCGA C={row['tcga_lihc_cindex']:.3f}, "
                      f"GSE14520 C={row['gse14520_cindex']:.3f}, "
                      f"mean={row['mean_cindex']:.3f}"
                      f"{' ★ THIS STUDY' if row['source_type'] == 'this_study' else ''}")

    readme += [
        "",
        f"## Ranking (n={ranked.shape[0]})",
        f"- This study TCGA rank: {int(this_row['tcga_rank'])}/{ranked.shape[0]}",
        f"- This study GSE14520 rank: {int(this_row['gse14520_rank'])}/{ranked.shape[0]}",
        f"- This study mean rank: {int(this_row['mean_rank'])}/{ranked.shape[0]}",
        "",
        "## Note",
        "- This is a PILOT run. Does NOT replace the main block16 output.",
    ]
    (OUT_DIR / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")


def main() -> None:
    reset_output_dirs()
    df = build_comparison_table()
    ranked = rank_table(df)
    write_outputs(ranked)
    plot_figure(ranked)
    shutil.copy2(Path(__file__), CODE_DIR / Path(__file__).name)
    print(ranked[["signature_label", "tcga_lihc_cindex", "gse14520_cindex", "mean_cindex", "tcga_rank", "gse14520_rank", "mean_rank"]].to_string(index=False))


if __name__ == "__main__":
    main()
