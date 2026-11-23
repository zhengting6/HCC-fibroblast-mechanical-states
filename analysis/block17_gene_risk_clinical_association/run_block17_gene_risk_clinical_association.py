import shutil
import os
from pathlib import Path
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import colors
from matplotlib import pyplot as plt
from scipy import stats


def find_project_root() -> Path:
    for parent in [Path(__file__).resolve().parent, *Path(__file__).resolve().parents]:
        if (parent / "analysis").is_dir() and (parent / "data").is_dir():
            return parent
    raise FileNotFoundError("Could not locate project root from script path.")


PROJECT_DIR = find_project_root()
os.chdir(str(PROJECT_DIR))

ROOT = PROJECT_DIR / "results" / "block17_gene_risk_clinical_association"
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
CODE_DIR = ROOT / "code"

RISK_PATH = PROJECT_DIR / "results" / "block15_101_machine_learning" / "data" / "block15_tcga_risk_scores.tsv"
CLIN_PATH = PROJECT_DIR / "data" / "tcga_lihc" / "processed" / "clinical_merged.tsv"
FEATURE_PATH = PROJECT_DIR / "results" / "block15_101_machine_learning" / "data" / "block15_final_model_features.tsv"


PALETTES = {
    "age_group": ["#fb7185", "#38bdf8"],
    "gender_group": ["#f472b6", "#14b8a6"],
    "stage_group": ["#f59e0b", "#84cc16", "#06b6d4"],
    "t_group": ["#f97316", "#22c55e", "#8b5cf6"],
}

FEATURE_LABELS = {
    "age_group": "Age Group",
    "gender_group": "Sex",
    "stage_group": "AJCC Stage",
    "t_group": "Pathologic T",
}


def bh_adjust(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(np.where(np.isfinite(pvals), pvals, np.inf))
    ranked = pvals[order]
    adj = np.full(n, np.nan)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        p = ranked[i]
        if not np.isfinite(p):
            continue
        val = min(prev, p * n / (i + 1))
        prev = val
        adj[order[i]] = val
    return adj


def clean_stage(series: pd.Series) -> pd.Categorical:
    s = series.astype(str).str.upper().str.replace("STAGE ", "", regex=False)
    mapping = {
        "I": "I",
        "IA": "I",
        "IB": "I",
        "II": "II",
        "IIA": "II",
        "IIB": "II",
        "III": "III/IV",
        "IIIA": "III/IV",
        "IIIB": "III/IV",
        "IIIC": "III/IV",
        "IV": "III/IV",
        "IVA": "III/IV",
        "IVB": "III/IV",
    }
    out = s.map(mapping)
    return pd.Categorical(out, categories=["I", "II", "III/IV"], ordered=True)


def clean_t(series: pd.Series) -> pd.Categorical:
    s = series.astype(str).str.upper().str.extract(r"(T[0-4])", expand=False)
    s = s.replace({"T3": "T3/T4", "T4": "T3/T4"})
    s = s.where(s.isin(["T1", "T2", "T3/T4"]))
    return pd.Categorical(s, categories=["T1", "T2", "T3/T4"], ordered=True)


def p_to_star(p):
    if not np.isfinite(p):
        return "ns"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def p_to_short_label(p):
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def format_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 1e-3:
        return f"{p:.1e}"
    return f"{p:.3f}"


def summarize_association(df: pd.DataFrame, value_col: str, feature_col: str):
    sub = df[[value_col, feature_col]].dropna().copy()
    categories = list(sub[feature_col].cat.categories if hasattr(sub[feature_col], "cat") else sorted(sub[feature_col].unique()))
    sub = sub[sub[feature_col].isin(categories)]
    codes = sub[feature_col].astype("category").cat.codes + 1
    rho, rho_p = stats.spearmanr(codes, sub[value_col])
    groups = [g[value_col].values for _, g in sub.groupby(feature_col, observed=True)]
    if len(groups) == 2:
        _, p = stats.mannwhitneyu(groups[0], groups[1], alternative="two-sided")
    else:
        _, p = stats.kruskal(*groups)
    medians = sub.groupby(feature_col, observed=True)[value_col].median().to_dict()
    delta = list(medians.values())[-1] - list(medians.values())[0]
    return {
        "feature": feature_col,
        "n": sub.shape[0],
        "p_value": p,
        "spearman_rho": rho,
        "spearman_p": rho_p,
        "median_delta_last_minus_first": delta,
        "group_medians": medians,
    }


def add_panel_label(ax, label):
    ax.text(-0.16, 1.08, label, transform=ax.transAxes, fontsize=18, fontweight="bold", va="top")


def add_group_bracket(ax, n_groups: int, y_values: pd.Series, label: str) -> None:
    if n_groups < 2:
        return
    finite = pd.to_numeric(y_values, errors="coerce").dropna()
    if finite.empty:
        return
    y_min = float(finite.min())
    y_max = float(finite.max())
    y_span = y_max - y_min
    if not np.isfinite(y_span) or y_span == 0:
        y_span = max(abs(y_max), 1.0)
    y = y_max + 0.10 * y_span
    tick = 0.035 * y_span
    ax.plot([0, 0, n_groups - 1, n_groups - 1], [y - tick, y, y, y - tick], color="#111827", linewidth=1.0, clip_on=False)
    ax.text((n_groups - 1) / 2, y + tick, label, ha="center", va="bottom", fontsize=12, fontweight="bold", clip_on=False)
    ax.set_ylim(y_min - 0.08 * y_span, y + 0.20 * y_span)


def save_axis_panel(fig, ax, basename: str, pad_inches: float = 0.22, extra_axes=None):
    """Export one rendered axis as its own panel file."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    axes = [ax] + list(extra_axes or [])
    bboxes = [axis.get_tightbbox(renderer) for axis in axes]
    bbox = bboxes[0].union(bboxes)
    bbox = bbox.expanded(1.04, 1.08)
    bbox = bbox.transformed(fig.dpi_scale_trans.inverted())
    fig.savefig(FIG_DIR / f"{basename}.png", dpi=320, bbox_inches=bbox, pad_inches=pad_inches, facecolor="white")
    fig.savefig(FIG_DIR / f"{basename}.pdf", bbox_inches=bbox, pad_inches=pad_inches, facecolor="white")


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    for path in (DATA_DIR, FIG_DIR):
        if path.exists():
            shutil.rmtree(path)
        path.mkdir(parents=True, exist_ok=True)
    CODE_DIR.mkdir(parents=True, exist_ok=True)

    risk = pd.read_csv(RISK_PATH, sep="\t")
    clin = pd.read_csv(CLIN_PATH, sep="\t")
    genes = pd.read_csv(FEATURE_PATH, sep="\t")["gene_symbol"].tolist()

    df = risk.merge(clin, on="sample_id", how="left")
    df["age_group"] = pd.cut(df["age_at_diagnosis_years"], [-1, 60, 200], labels=["<=60", ">60"], ordered=True)
    df["gender_group"] = pd.Categorical(df["gender"].str.title(), categories=["Female", "Male"], ordered=True)
    df["stage_group"] = clean_stage(df["ajcc_pathologic_stage"])
    df["t_group"] = clean_t(df["ajcc_pathologic_t"])

    risk_center = df["risk_score"].mean(skipna=True)
    risk_scale = df["risk_score"].std(skipna=True)
    if not np.isfinite(risk_scale) or risk_scale == 0:
        risk_scale = 1.0
    df["scaled_risk"] = (df["risk_score"] - risk_center) / risk_scale

    feature_cols = ["age_group", "gender_group", "stage_group", "t_group"]
    unavailable_features = pd.DataFrame(
        [
            {
                "clinical_feature": "histologic_grade",
                "status": "not_available",
                "reason": "No histologic grade column is present in data/tcga_lihc/processed/clinical_merged.tsv.",
            },
            {
                "clinical_feature": "tumor_stage",
                "status": "not_available",
                "reason": "The local tumor_stage column contains no usable non-missing values.",
            },
        ]
    )

    df.to_csv(DATA_DIR / "block17_tcga_clinical_risk_gene.tsv", sep="\t", index=False)

    count_rows = []
    for feat in feature_cols:
        counts = df[feat].value_counts(dropna=False)
        for group, n in counts.items():
            count_rows.append({"feature": feat, "group": str(group), "n": int(n)})
    counts_df = pd.DataFrame(count_rows)
    counts_df.to_csv(DATA_DIR / "block17_feature_group_counts.tsv", sep="\t", index=False)
    unavailable_features.to_csv(DATA_DIR / "block17_unavailable_clinical_features.tsv", sep="\t", index=False)

    gene_stats = []
    for gene in genes:
        for feat in feature_cols:
            stats_row = summarize_association(df, gene, feat)
            stats_row["gene_symbol"] = gene
            gene_stats.append(stats_row)
    gene_stats_df = pd.DataFrame(gene_stats)
    gene_stats_df["fdr"] = bh_adjust(gene_stats_df["p_value"].values)
    gene_stats_df["spearman_fdr"] = bh_adjust(gene_stats_df["spearman_p"].values)
    gene_stats_df.to_csv(DATA_DIR / "block17_gene_feature_stats.tsv", sep="\t", index=False)

    risk_stats = []
    for feat in feature_cols:
        stats_row = summarize_association(df, "scaled_risk", feat)
        risk_stats.append(stats_row)
    risk_stats_df = pd.DataFrame(risk_stats)
    risk_stats_df["fdr"] = bh_adjust(risk_stats_df["p_value"].values)
    risk_stats_df.to_csv(DATA_DIR / "block17_risk_feature_stats.tsv", sep="\t", index=False)

    summary_lines = [
        f"genes\t{','.join(genes)}",
        f"n_samples\t{df.shape[0]}",
        "clinical_features_evaluated\tAge Group,Sex,AJCC Stage,Pathologic T",
        "clinical_features_not_evaluated\thistologic_grade_missing;tumor_stage_empty",
        "master_figure\tfigures/Block17_master_gene_risk_clinical_association.png",
        "individual_panels\tBlock17_panel_A_gene_clinical_association_map.png; Block17_panel_B_risk_score_clinical_trends.png; Block17_panel_C_risk_score_by_age_group.png; Block17_panel_D_risk_score_by_sex.png; Block17_panel_E_risk_score_by_ajcc_stage.png; Block17_panel_F_risk_score_by_pathologic_t.png",
    ]
    for _, row in risk_stats_df.sort_values("fdr").iterrows():
        summary_lines.append(
            f"{row['feature']}\tp={row['p_value']:.6g}\tfdr={row['fdr']:.6g}\trho={row['spearman_rho']:.3f}\tdelta={row['median_delta_last_minus_first']:.3f}"
        )
    (ROOT / "summary.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    sns.set_theme(style="whitegrid")
    fig = plt.figure(figsize=(16, 12))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.15, 1.15], width_ratios=[1.15, 1.15, 1.0, 1.0], hspace=0.55, wspace=0.55)

    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[1, 0:2])
    axD = fig.add_subplot(gs[1, 2:4])
    axE = fig.add_subplot(gs[2, 0:2])
    axF = fig.add_subplot(gs[2, 2:4])

    # Panel A: bubble map
    plot_gene = gene_stats_df.copy()
    x_labels = [FEATURE_LABELS[x] for x in feature_cols]
    y_labels = genes
    cmap = colors.LinearSegmentedColormap.from_list("clinical_div", ["#1d9a8a", "#f8fafc", "#d95574"])

    max_log = np.nanmax(-np.log10(plot_gene["fdr"].clip(lower=1e-12)))
    for i, gene in enumerate(y_labels):
        for j, feat in enumerate(feature_cols):
            row = plot_gene[(plot_gene["gene_symbol"] == gene) & (plot_gene["feature"] == feat)].iloc[0]
            logv = -np.log10(max(row["fdr"], 1e-12))
            size = 180 + (logv / max_log) * 1150
            axA.scatter(
                j,
                len(y_labels) - 1 - i,
                s=size,
                c=[row["spearman_rho"]],
                cmap=cmap,
                vmin=-0.45,
                vmax=0.45,
                edgecolors="#334155",
                linewidths=1.1,
            )
            axA.text(
                j,
                len(y_labels) - 1 - i,
                p_to_star(row["fdr"]),
                ha="center",
                va="center",
                fontsize=11,
                fontweight="bold",
                color="#0f172a",
            )

    axA.set_xticks(range(len(x_labels)))
    axA.set_xticklabels(x_labels, fontsize=11, fontweight="bold")
    axA.set_yticks(range(len(y_labels)))
    axA.set_yticklabels(list(reversed(y_labels)), fontsize=11, fontweight="bold")
    axA.set_xlim(-0.6, len(x_labels) - 0.4)
    axA.set_ylim(-0.6, len(y_labels) - 0.4)
    axA.set_title("Clinical association map of Block 15 prognostic genes", fontsize=15, fontweight="bold", pad=12)
    axA.text(0.99, 1.03, "Bubble size = -log10(FDR)", transform=axA.transAxes, ha="right", va="bottom", fontsize=9.6, color="#475569")
    axA.grid(True, color="#e2e8f0", linewidth=0.9)
    for spine in ("top", "right"):
        axA.spines[spine].set_visible(False)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-0.45, 0.45))
    cbar = fig.colorbar(sm, ax=axA, fraction=0.035, pad=0.02)
    cbar.set_label("Spearman rho", fontsize=10)

    # Panel B: lollipop
    risk_plot = risk_stats_df.copy()
    risk_plot["feature_label"] = risk_plot["feature"].map(FEATURE_LABELS)
    risk_plot = risk_plot.sort_values("spearman_rho")
    y = np.arange(risk_plot.shape[0])
    axB.hlines(y, 0, risk_plot["spearman_rho"], color="#cbd5e1", linewidth=3)
    colors_l = ["#d95574" if v > 0 else "#1d9a8a" for v in risk_plot["spearman_rho"]]
    axB.scatter(risk_plot["spearman_rho"], y, s=170, c=colors_l, edgecolors="#334155", linewidths=1.1, zorder=3)
    for idx, row in enumerate(risk_plot.itertuples(index=False)):
        axB.text(row.spearman_rho + 0.015, idx, f"{row.spearman_rho:.2f}  ({p_to_short_label(row.fdr)})", va="center", fontsize=10)
    axB.axvline(0, color="#94a3b8", linestyle="--", linewidth=1.0)
    axB.set_yticks(y)
    axB.set_yticklabels(risk_plot["feature_label"], fontsize=11, fontweight="bold")
    axB.set_xlabel("Spearman rho with scaled risk score", fontsize=11)
    axB.set_title("Risk score trend across clinical features", fontsize=15, fontweight="bold", pad=12)
    axB.grid(axis="x", color="#e2e8f0", linewidth=0.9)
    for spine in ("top", "right"):
        axB.spines[spine].set_visible(False)

    # Panels C-F: styled risk distributions
    panel_axes = {"age_group": axC, "gender_group": axD, "stage_group": axE, "t_group": axF}
    for feat, ax in panel_axes.items():
        sub = df[["scaled_risk", feat]].dropna().copy()
        categories = list(sub[feat].cat.categories)
        sub[feat] = pd.Categorical(sub[feat], categories=categories, ordered=True)
        palette = PALETTES[feat]
        sns.violinplot(
            data=sub,
            x=feat,
            y="scaled_risk",
            hue=feat,
            order=categories,
            hue_order=categories,
            palette=palette,
            inner=None,
            cut=0,
            linewidth=0,
            saturation=0.95,
            dodge=False,
            ax=ax,
        )
        sns.boxplot(
            data=sub,
            x=feat,
            y="scaled_risk",
            hue=feat,
            order=categories,
            hue_order=categories,
            palette=palette,
            width=0.24,
            showcaps=True,
            boxprops={"alpha": 0.96, "zorder": 3},
            medianprops={"color": "#0f172a", "linewidth": 1.6},
            whiskerprops={"linewidth": 1.3},
            showfliers=False,
            dodge=False,
            ax=ax,
        )
        sns.stripplot(
            data=sub,
            x=feat,
            y="scaled_risk",
            hue=feat,
            order=categories,
            hue_order=categories,
            palette=palette,
            size=2.4,
            jitter=0.22,
            alpha=0.52,
            linewidth=0,
            dodge=False,
            ax=ax,
        )
        if ax.get_legend() is not None:
            ax.get_legend().remove()
        counts = sub[feat].value_counts().reindex(categories)
        labels = [f"{c}\n(n={int(counts[c])})" for c in categories]
        stat_row = risk_stats_df.loc[risk_stats_df["feature"] == feat].iloc[0]
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, fontsize=10, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel("Scaled risk score", fontsize=10.5)
        add_group_bracket(ax, len(categories), sub["scaled_risk"], p_to_short_label(stat_row["fdr"]))
        ax.set_title(FEATURE_LABELS[feat], fontsize=13, fontweight="bold", pad=10)
        ax.grid(axis="y", color="#e2e8f0", linewidth=0.9)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    add_panel_label(axA, "A")
    add_panel_label(axB, "B")
    add_panel_label(axC, "C")
    add_panel_label(axD, "D")
    add_panel_label(axE, "E")
    add_panel_label(axF, "F")

    fig.suptitle(
        "Block 17. Relationships of Block 15 prognostic genes and risk score with clinical features",
        fontsize=18,
        fontweight="bold",
        y=0.99,
    )
    fig.text(
        0.5,
        0.015,
        "Positive rho indicates higher expression or higher scaled risk in older, male, or more advanced clinical groups.",
        ha="center",
        fontsize=10.5,
        color="#475569",
    )

    out = FIG_DIR / "Block17_gene_risk_clinical_association.png"
    fig.savefig(out, dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block17_gene_risk_clinical_association.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block17_master_gene_risk_clinical_association.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block17_master_gene_risk_clinical_association.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block17_master_clean.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block17_master_clean.pdf", bbox_inches="tight", facecolor="white")
    for panel_ax, panel_name in [
        (axA, "Block17_panel_A_gene_clinical_association_map"),
        (axB, "Block17_panel_B_risk_score_clinical_trends"),
        (axC, "Block17_panel_C_risk_score_by_age_group"),
        (axD, "Block17_panel_D_risk_score_by_sex"),
        (axE, "Block17_panel_E_risk_score_by_ajcc_stage"),
        (axF, "Block17_panel_F_risk_score_by_pathologic_t"),
    ]:
        save_axis_panel(fig, panel_ax, panel_name, extra_axes=[cbar.ax] if panel_ax is axA else None)
    for old_name, new_name in [
        ("Block17A_gene_clinical_association_map", "Block17_panel_A_gene_clinical_association_map"),
        ("Block17B_risk_score_clinical_trends", "Block17_panel_B_risk_score_clinical_trends"),
        ("Block17C_risk_score_by_age_group", "Block17_panel_C_risk_score_by_age_group"),
        ("Block17D_risk_score_by_sex", "Block17_panel_D_risk_score_by_sex"),
        ("Block17E_risk_score_by_ajcc_stage", "Block17_panel_E_risk_score_by_ajcc_stage"),
        ("Block17F_risk_score_by_pathologic_t", "Block17_panel_F_risk_score_by_pathologic_t"),
    ]:
        shutil.copy2(FIG_DIR / f"{new_name}.png", FIG_DIR / f"{old_name}.png")
        shutil.copy2(FIG_DIR / f"{new_name}.pdf", FIG_DIR / f"{old_name}.pdf")
    plt.close(fig)
    readme = [
        "# Block 17: prognostic genes, risk score, and clinical characteristics",
        "",
        "Method implemented:",
        "- In TCGA-LIHC survival tumors, Block 15 prognostic gene expression and the Block 15 risk score were compared across available clinical subgroups.",
        "- Clinical features evaluated: age group, sex, AJCC stage, and pathologic T stage.",
        "- Histologic grade was not evaluated because the local TCGA-LIHC clinical table does not contain a usable grade field; the local tumor_stage field is empty.",
        "",
        "Inputs:",
        "- `results/block15_101_machine_learning/data/block15_tcga_risk_scores.tsv`",
        "- `results/block15_101_machine_learning/data/block15_final_model_features.tsv`",
        "- `data/tcga_lihc/processed/clinical_merged.tsv`",
        "",
        f"Block 15 prognostic genes: {', '.join(genes)}",
        "",
        "Main outputs:",
        "- `figures/Block17_master_gene_risk_clinical_association.png`",
        "- `figures/Block17_gene_risk_clinical_association.png`",
        "- `figures/Block17_panel_A_gene_clinical_association_map.png`",
        "- `figures/Block17_panel_B_risk_score_clinical_trends.png`",
        "- `figures/Block17_panel_C_risk_score_by_age_group.png`",
        "- `figures/Block17_panel_D_risk_score_by_sex.png`",
        "- `figures/Block17_panel_E_risk_score_by_ajcc_stage.png`",
        "- `figures/Block17_panel_F_risk_score_by_pathologic_t.png`",
        "- `data/block17_tcga_clinical_risk_gene.tsv`",
        "- `data/block17_gene_feature_stats.tsv`",
        "- `data/block17_risk_feature_stats.tsv`",
        "- `data/block17_unavailable_clinical_features.tsv`",
    ]
    (ROOT / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")
    code_copy_path = CODE_DIR / Path(__file__).name
    if Path(__file__).resolve() != code_copy_path.resolve():
        shutil.copy2(Path(__file__), code_copy_path)
    print(out)


if __name__ == "__main__":
    main()
