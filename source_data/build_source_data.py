"""Build source-data sheets for computational panels in the eight main figures.

Python-drawn panels (Figures 1, 2, 4, 5) are re-derived here with the same
inputs, filters and calculations as python_source/Figure{N}/Figure{N}_code_highres.py.
R-drawn panels (Figures 3, 6, 8) are read from source_data/csv_R/, which
export_source_data_R_panels.R writes from the plotted ggplot objects. Experimental
source data for Figure 7 and Figure 8h-j are supplied separately with the article.

Run:  Rscript source_data/export_source_data_R_panels.R
      python3 source_data/build_source_data.py
"""
import glob
import itertools
import os

import numpy as np
import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from statsmodels.nonparametric.smoothers_lowess import lowess

ROOT = os.path.abspath(os.getenv("LIHC_ROOT", "."))
RCSV = f"{ROOT}/source_data/csv_R"
OUT = f"{ROOT}/source_data/Source_Data_computational.xlsx"


def g(p):
    return glob.glob(f"{ROOT}/{p}")[0]


def rd(p, **kw):
    return pd.read_csv(g(p), sep=kw.pop("sep", "\t"), **kw)


def rcsv(name):
    return pd.read_csv(f"{RCSV}/{name}.csv")


SHEETS = []  # (sheet_name, description, DataFrame)


def add(name, desc, df):
    SHEETS.append((name, desc, df.reset_index(drop=True)))


CT_ORDER = ["Fibroblast", "Endothelial", "Hepatocyte", "Myeloid", "T/NK", "B"]
ORD = ["LMS", "MMS", "HMS"]

# ============================== Figure 1 ==============================
pc = rd("results/block03_*/data/block03_mechanical_activity_scores_per_cell.tsv.gz", compression="gzip")
trs = pd.read_csv(g("results/block02_*/data/block02_per_cell_trs_export.csv"))
pc = pc.merge(trs[["cell_id", "TRS"]], left_on="Cell", right_on="cell_id", how="left")
pc["celltype"] = pc["celltype"].str.replace("_", "/")
add("Fig1a,e,f,j", "Per-cell UMAP coordinates, annotated cell type, scPagwas trait-relevance score (TRS; e and f) and composite "
    "mechanical activity score (j). n = 69,453 cells.",
    pc[["Cell", "sample", "disease_group", "celltype", "UMAP_1", "UMAP_2", "TRS", "Scoring"]]
    .rename(columns={"Cell": "cell_id", "Scoring": "composite_mechanical_score"}))

mk = rd("results/block01_*/data/block01_marker_dotplot_log_normalized_expression.tsv")
MARK = ["CD3D", "NKG7", "MS4A1", "CD79A", "LYZ", "C1QA", "COL1A1", "DCN", "PECAM1", "VWF", "ALB", "APOA1"]
sub = mk[mk.Gene.isin(MARK) & mk.CellType.isin(CT_ORDER)].copy()
sub["scaled_avg_expression"] = sub.groupby("Gene")["avg_log_normalized_expression"].transform(
    lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else 0)
add("Fig1b", "Canonical-marker dot plot: percentage of cells expressing each marker (dot size) and gene-wise z-score of "
    "average log-normalized expression across the six cell types (colour).",
    sub[["CellType", "Gene", "pct_expressed", "avg_log_normalized_expression", "scaled_avg_expression"]])

samp = rd("results/block02_*/data/block02_scpagwas_sample_celltype_summary.tsv")
samp = samp[samp.hcc_control_group.isin(["Control", "HCC"])].copy()
samp["celltype"] = samp["celltype"].str.replace("_", "/")
samp = samp[samp.celltype.isin(CT_ORDER)]
tt = rd("results/block02_*/data/block02_scpagwas_sample_level_celltype_tests.tsv")
tt = tt[tt.celltype.isin(CT_ORDER)][["celltype", "n_group_1", "n_group_2", "p_value", "p_adj_BH"]].rename(
    columns={"n_group_1": "n_control", "n_group_2": "n_HCC", "p_value": "wilcoxon_P", "p_adj_BH": "BH_FDR"})
add("Fig1g", "Sample-level mean TRS per cell type in adjacent-normal (Control) and primary HCC samples. "
    "Two-sided Wilcoxon rank-sum tests, BH-adjusted across cell types (statistics in the second table, to the right).",
    pd.concat([samp[["sample", "hcc_control_group", "celltype", "n_cells", "trs_mean"]].reset_index(drop=True),
               pd.DataFrame({"": [""] * len(samp)}), tt.reset_index(drop=True)], axis=1))

meth = rd("results/block03_*/data/block03_method_celltype_summary.tsv")
meth["celltype"] = meth["celltype"].str.replace("_", "/")
piv = meth.pivot_table(index="celltype", columns="method", values="mean_score").reindex(CT_ORDER)
z = (piv - piv.mean()) / piv.std()
methods = ["AUCell", "AddModuleScore", "UCell", "singscore", "ssGSEA", "Scoring"]
f1g = piv[methods].add_suffix("_mean").join(z[methods].add_suffix("_within_method_z")).reset_index()
f1g.columns = [c.replace("Scoring", "Composite") for c in f1g.columns]
add("Fig1k", "Five-algorithm consensus: mean per-cell score of each algorithm by cell type and the within-method "
    "z-score across cell types (colour). Composite = mean of the five standardized scores.", f1g)

evid = rd("results/block03_*/data/block03_key_cell_evidence_table.tsv")
evid["celltype"] = evid["celltype"].str.replace("_", "/")
add("Fig1o", "Key-cell nomination evidence: HCC minus control differences (raw delta) in cell abundance, TRS and "
    "mechanical activity; cell-level BH-adjusted P values used by the exploratory nomination screen.",
    evid[["celltype", "prop_delta_hcc_control", "trs_delta_hcc_control", "trs_p_adj_BH",
          "mech_delta_hcc_control", "mech_p_adj_BH", "mean_scoring"]])

# ============================== Figure 2 ==============================
f2 = rd("results/block04_*/data/block04_key_cell_scores_with_states.tsv.gz", compression="gzip")
q1, q3 = f2["Scoring"].quantile([.25, .75])
add("Fig2a-c", f"Per-fibroblast UMAP coordinates, composite mechanical score and quartile-defined state (n = {len(f2):,}). "
    f"Quartile thresholds used in c: Q1 = {q1:.4f}, Q3 = {q3:.4f}.",
    f2[["Cell", "sample", "disease_group", "UMAP_1", "UMAP_2", "Scoring", "MechanicalState"]]
    .rename(columns={"Cell": "cell_id", "Scoring": "composite_mechanical_score"}))

sm = f2.groupby(["sample", "disease_group", "MechanicalState"]).size().rename("n_cells").reset_index()
sm["fraction"] = sm["n_cells"] / sm.groupby("sample")["n_cells"].transform("sum")
add("Fig2e", "Fibroblast-state fractions per sample (adjacent-normal Control and primary HCC).",
    sm.sort_values(["disease_group", "sample", "MechanicalState"]))

add("Fig2f", "Observed-to-expected (Ro/e) fibroblast-state enrichment by tissue group.",
    rd("results/block04_*/data/block04_roe_hcc_control_enrichment.tsv"))

milo = rd("results/block04_*/data/style_rerun/block04_milor_DA_with_state_seed20261012.tsv")
add("Fig2g", "MiloR neighbourhood differential abundance (HCC vs control); dominant state assigned with annotateNhoods. "
    "Points with SpatialFDR < 0.05 are coloured in the figure.",
    milo[["Nhood", "MechanicalState", "MechanicalState_fraction", "logFC", "PValue", "SpatialFDR"]])

deg = rd("results/block04_*/data/block04_hms_vs_lms_deg.tsv")
deg["class"] = np.select([(deg.avg_log2FC > 0.5) & (deg.p_val_adj < 0.05), (deg.avg_log2FC < -0.5) & (deg.p_val_adj < 0.05)],
                         ["HMS-up", "LMS-up"], "not significant")
add("Fig2h", "HMS versus LMS differential expression (Seurat FindMarkers, Wilcoxon). Significance: BH FDR < 0.05 and "
    "|average log2 fold change| > 0.5.", deg)

p5 = rd("results/block05_*/data/block05_key_cell_scores_with_cytotrace_monocle2.tsv.gz", compression="gzip")
add("Fig2i,l", "Per-fibroblast CytoTRACE2 relative potency score (CytoTRACE2_Relative; i) and DDRTree-MST pseudotime with the composite mechanical score (l), by mechanical state.",
    p5[["Cell", "MechanicalState", "CytoTRACE", "Monocle2_pseudotime", "Scoring"]]
    .rename(columns={"Cell": "cell_id", "CytoTRACE": "CytoTRACE2_relative_score", "Scoring": "composite_mechanical_score"}))

traj = rd("results/block05_*/data/block05_monocle2_ddrtree_coordinates_edges.tsv")
add("Fig2k", "DDRTree embedding: cell coordinates with pseudotime (record_type = cell) and minimum-spanning-tree "
    "segments (record_type = edge; x,y to xend,yend).", traj)

x = p5["Monocle2_pseudotime"].to_numpy(float); y = p5["Scoring"].to_numpy(float)
grid = np.linspace(np.nanmin(x), np.nanmax(x), 160)
fit = lowess(y, x, frac=0.25, it=1, return_sorted=True)
smooth = np.interp(grid, fit[:, 0], fit[:, 1])
rng = np.random.default_rng(20261013); boots = []
for _ in range(200):
    idx = rng.integers(0, len(x), len(x))
    b = lowess(y[idx], x[idx], frac=0.25, it=1, return_sorted=True)
    boots.append(np.interp(grid, b[:, 0], b[:, 1]))
lo, hi = np.percentile(np.asarray(boots), [2.5, 97.5], axis=0)
add("Fig2l_LOWESS", "Overall robust LOWESS fit (frac = 0.25, one robustifying iteration) of composite mechanical score on "
    "pseudotime, with 95% pointwise interval from 200 cell-level bootstrap resamples (seed 20261013).",
    pd.DataFrame({"pseudotime_grid": grid, "lowess_fit": smooth, "ci95_lower": lo, "ci95_upper": hi}))

# ============================== Figure 3 ==============================
add("Fig3a", "Aggregate CellChat communication weight between sender (source) and receiver (target) groups.", rcsv("Fig3a"))
add("Fig3b", "Outgoing communication probability of the 12 highest-total-probability pathways per fibroblast state.", rcsv("Fig3b"))
add("Fig3c", "Laminin ligand-receptor interaction probabilities sent by each fibroblast state, summed across receivers.", rcsv("Fig3c"))
add("Fig3d", "The 12 highest outgoing pathways from HMS fibroblasts; ecm = ECM-associated pathway.", rcsv("Fig3d"))

# ============================== Figure 4 ==============================
spot = rd("results/block10_*/results/cell2location_*/block10_cell2location_12sample_spot_abundance.tsv")
REP = "HCC-2T"
add("Fig4a", f"cell2location-inferred LMS, MMS and HMS fibroblast-state abundance per spot in the representative {REP} section.",
    spot[spot["sample"] == REP][["spot_id", "spatial_x", "spatial_y", "Fibroblast_LMS", "Fibroblast_MMS", "Fibroblast_HMS"]])
absamp = rd("results/block10_*/results/cell2location_*/block10_HMS_MMS_LMS_abundance_by_sample.tsv")
add("Fig4b", "Per-section fibroblast-state composition (mean abundance share) across all 12 sections.",
    absamp[["sample", "patient", "site_code", "state", "mean_abundance", "mean_abundance_share"]])
ps = rd("results/block11_*/data/block11_spatial_pseudotime_by_spot.tsv")
add("Fig4d", f"stLearn spatial pseudotime per spot in {REP}.",
    ps[ps["sample"] == REP][["spot_id", "spatial_x", "spatial_y", "spatial_pseudotime"]])
along = rd("results/block11_*/data/block11_state_abundance_along_spatial_pseudotime.tsv")
ag = along.groupby("trajectory_bin")[["LMS_share_mean", "MMS_share_mean", "HMS_share_mean"]].mean().reset_index()
add("Fig4e", "Mean smoothed LMS, MMS and HMS shares in 12 equal-width pseudotime bins, averaged equally across the 12 sections "
    "(left); per-section bin values used for the average (right).",
    pd.concat([ag, pd.DataFrame({"": [""] * len(ag)}),
               along[["sample", "trajectory_bin", "n_spots", "LMS_share_mean", "MMS_share_mean", "HMS_share_mean"]]
               .add_prefix("section_")], axis=1))
bs = rd("results/block11_*/data/block11_spatial_trajectory_by_sample.tsv")
add("Fig4f", "Per-section Spearman correlations between spatial pseudotime and LMS or HMS state share (all 12 sections). "
    f"Median LMS ρ = {bs.lms_pseudotime_spearman_r.median():.3f}; median HMS ρ = {bs.hms_pseudotime_spearman_r.median():.3f}.",
    bs[["sample", "patient", "site_code", "n_spots", "lms_pseudotime_spearman_r", "hms_pseudotime_spearman_r"]])

moran = rd("results/block11_*/data/block11_morans_i_by_section.tsv")
for variable, panel in [("abundance", "S6e"), ("share", "S6f")]:
    add(panel,
        f"Moran's I for un-smoothed fibroblast-state {variable} in each spatial section. Directly adjacent Visium spots "
        "were connected using a section-specific distance threshold of 1.2 times the median nearest-neighbour distance; "
        "weights were row-standardized, isolated spots were excluded, and significance was assessed using 9,999 "
        "permutations with BH correction across 36 tests.",
        moran[moran["variable"] == variable][
            ["sample", "site_code", "state", "variable", "n_spots", "n_isolated_excluded",
             "morans_i", "perm_p", "bh_fdr", "seed"]])

# ============================== Figure 5 ==============================
men = rd("results/block12_*/data/block12_hdWGCNA_module_HMS_enrichment.tsv")
add("Fig5a", "hdWGCNA module-score difference between HMS and LMS fibroblasts; hms_related = positive difference, BH-adjusted "
    "Wilcoxon P < 0.05 and positive eigengene correlation with HMS.",
    men[["module", "n_genes", "delta_score_HMS_vs_LMS", "padj_score_HMS_vs_LMS", "cor_HMS_eigengene", "hms_related"]])

mem = rd("results/block13_*/data/block13_gene_membership_matrix.tsv")
truth = lambda s: s.astype(str).str.upper().eq("TRUE")
hms_module = rd("results/block13_*/data/block13_hms_related_all_module_gene_set.tsv")
sets = {"TCGA up-DEG": set(mem.loc[truth(mem.bulk_up), "gene_symbol"]),
        "Mechanical gene": set(mem.loc[truth(mem.mechanical_related), "gene_symbol"]),
        "HMS-up DEG": set(mem.loc[truth(mem.hms_up_deg), "gene_symbol"]),
        "HMS module": set(hms_module.iloc[:, 0].astype(str))}
names = list(sets); rows = []
for k in range(1, 5):
    for combo in itertools.combinations(range(4), k):
        inside = set.intersection(*[sets[names[i]] for i in combo])
        outside = set().union(*[sets[names[i]] for i in range(4) if i not in combo]) if k < 4 else set()
        n = len(inside - outside)
        if n:
            rows.append({"intersection": " & ".join(names[i] for i in combo), "n_sets": k, "exclusive_genes": n})
ups = pd.DataFrame(rows).sort_values(["n_sets", "exclusive_genes"], ascending=[False, False])
assert ups.iloc[0].exclusive_genes == 54
add("Fig5d", "UpSet plot: exclusive intersection sizes (left) and set sizes (right).",
    pd.concat([ups.reset_index(drop=True), pd.DataFrame({"": [""] * len(ups)}),
               pd.DataFrame({"set": names, "set_size": [len(sets[n]) for n in names]})], axis=1))

vol = mem[mem.tcga_logFC.notna() & mem.tcga_neglog10FDR.notna()].copy()
add("Fig5e", "TCGA-LIHC tumour-versus-normal differential expression (limma-voom) for all genes; candidate = one of the 54 "
    "four-way-intersection genes.",
    vol[["gene_symbol", "tcga_logFC", "tcga_adj.P.Val", "tcga_neglog10FDR", "candidate_gene"]])

bench = rd("results/block15_*/data/block15_model_benchmark.tsv")
best = rd("results/block15_*/data/block15_best_model.tsv").iloc[0]
add("Fig5g", "The 15 highest-ranked survival-model configurations by mean of TCGA-LIHC 10-fold CV and GSE14520 C-index.",
    bench.sort_values("mean_cindex", ascending=False).head(15)[
        ["model_id", "family", "label", "tcga_cv_cindex", "gse14520_cindex", "mean_cindex", "selected_genes"]])

tcga = rd("results/block15_*/data/block15_tcga_risk_scores.tsv")
gse = rd("results/block15_*/data/block15_gse14520_risk_scores.tsv")


def harrell_cindex(time, event, risk):
    time = np.asarray(time, float); event = np.asarray(event, bool); risk = np.asarray(risk, float)
    keep = np.isfinite(time) & np.isfinite(risk); time, event, risk = time[keep], event[keep], risk[keep]
    comp = (time[:, None] < time[None, :]) & event[:, None]
    n = comp.sum()
    return ((risk[:, None] > risk[None, :]) * comp).sum() / n + 0.5 * ((risk[:, None] == risk[None, :]) * comp).sum() / n


def boot_ci(data, col, seed, n_boot=1000):
    r = np.random.default_rng(seed); vals = []
    for _ in range(n_boot):
        idx = r.integers(0, len(data), len(data))
        v = harrell_cindex(data.surv_time.iloc[idx], data.surv_event.iloc[idx], data[col].iloc[idx])
        if np.isfinite(v): vals.append(v)
    return np.percentile(vals, [2.5, 97.5])


ci = {"TCGA 10-fold CV": boot_ci(tcga, "risk_score", 2026101301),
      "TCGA apparent (training)": boot_ci(tcga, "full_model_risk_score", 2026101302),
      "GSE14520 external": boot_ci(gse, "risk_score", 2026101303)}
f5e = pd.DataFrame({"estimate": list(ci),
                    "C_index": [best.tcga_cv_cindex, best.tcga_apparent_cindex, best.gse14520_cindex],
                    "ci95_lower": [v[0] for v in ci.values()], "ci95_upper": [v[1] for v in ci.values()]})
add("Fig5h", "C-index of the selected random survival forest with 95% percentile intervals from 1,000 patient-level "
    "bootstrap resamples within each cohort (seeds 2026101301-03).", f5e)

cox = rd("results/block15_*/data/block15_univariate_cox_ph.tsv")
add("Fig5i", "Univariate Cox proportional-hazards estimates (per 1-SD increase) in TCGA-LIHC.",
    cox[cox.gene_symbol.isin(["VEGFA", "LAMB1", "RAC1", "PLOD1"])][["gene_symbol", "HR", "lower95", "upper95", "p_value"]])
metrics = rd("results/block15_*/data/block15_validation_metrics.tsv")
cols = ["sample_id", "surv_time", "surv_event", "risk_score", "cutoff", "risk_group"]
add("Fig5l_TCGA-LIHC", f"TCGA-LIHC overall survival by median-split risk score (surv_time in days; plotted in years). "
    f"Two-sided log-rank P = {metrics.set_index('cohort').loc['TCGA-LIHC', 'logrank_p']:.2e}.", tcga[cols])
add("Fig5l_GSE14520", f"GSE14520 overall survival by median-split risk score (surv_time in years). "
    f"Two-sided log-rank P = {metrics.set_index('cohort').loc['GSE14520', 'logrank_p']:.2e}.", gse[cols])

from scipy.stats import spearmanr  # noqa: E402
ex = rd("results/block28_*/data/block28_spatial_expression.tsv")
ab = rd("results/block10_*/results/cell2location_*/block10_cell2location_12sample_spot_abundance.tsv")
sp = ab.merge(ex, left_on=["spot_id", "sample"], right_on=["spot_id", "slice"])
sp["HMS_share"] = sp["Fibroblast_HMS"] / sp[["Fibroblast_LMS", "Fibroblast_MMS", "Fibroblast_HMS"]].sum(axis=1)
rows = []
for sec, d in sp.groupby("sample"):
    for gene in ["LAMB1", "PLOD1", "RAC1", "VEGFA"]:
        rows.append({"section": sec, "site": d["site_code"].iloc[0], "n_spots": len(d), "gene": gene,
                     "spearman_rho_vs_HMS_share": spearmanr(d[f"{gene}_logCP10K"], d["HMS_share"])[0],
                     "spearman_rho_vs_HMS_abundance_sensitivity": spearmanr(d[f"{gene}_logCP10K"], d["Fibroblast_HMS"])[0]})
f5i = pd.DataFrame(rows)
summ = f5i.groupby("gene").spearman_rho_vs_HMS_share.agg(median="median", positive_sections=lambda v: int((v > 0).sum())).reset_index()
assert abs(summ.set_index("gene").loc["LAMB1", "median"] - 0.104) < 0.0005
add("Fig5m", "Section-wise Spearman correlation between each gene's spatial expression (log CP10K) and HMS share = "
    "HMS / (LMS + MMS + HMS) abundance; per-gene median and number of positive sections to the right. Spot-level P values "
    "are not reported because neighbouring spots are spatially dependent.",
    pd.concat([f5i, pd.DataFrame({"": [""] * len(f5i)}), summ], axis=1))

# ============================== Figure 6 ==============================
f6a = rcsv("Fig6a")[["sample_id", "stage_collapsed", "scaled_risk_score"]]
add("Fig6a", "Scaled four-gene risk score by AJCC stage (patients with stage information).", f6a)
add("Fig6c", "Multivariable Cox model (scaled risk score + AJCC stage; 240 complete cases).", rcsv("Fig6b"))
add("Fig6f", "Time-dependent ROC coordinates (false/true-positive fraction) and AUC of the nomogram at 1, 3 and 5 years.", rcsv("Fig6c"))
f6d = rcsv("Fig6d")
add("Fig6g", "Risk-group GO biological-process GSEA: six highest positively and six highest negatively enriched terms.",
    f6d[[c for c in ["ID", "short", "setSize", "NES", "pvalue", "p.adjust", "qvalue", "dir"] if c in f6d.columns]])
add("Fig6k", "GSVA z-scores of the 18 displayed pathways per patient, with scaled risk score and median-split risk group.", rcsv("Fig6e"))
add("Fig6j", "CIBERSORT-estimated fractions of the four immune-cell types differing between risk groups (BH FDR < 0.05).", rcsv("Fig6f"))
add("Fig6l", "The ten immune-checkpoint genes with the smallest BH FDR (all higher in high-risk tumours).", rcsv("Fig6g"))
add("Fig6m", "Median TIP cancer-immunity-cycle step scores by risk group; two-sided Wilcoxon tests, BH-adjusted.", rcsv("Fig6h"))

# ============================== Figure 8 ==============================
add("Fig8b", "Representative drugs with differential oncoPredict-predicted IC50 between risk groups (two-sided Wilcoxon, BH).",
    rcsv("Fig8a")[["drug_name", "drug", "n_high", "n_low", "median_high", "median_low", "delta_median", "p_value", "FDR",
                   "sensitivity_group"]])
add("Fig8a", "Predicted Navitoclax IC50 per patient by risk group (n = 152 per group).", rcsv("Fig8b"))
add("Fig8d", "AutoDock Vina predicted binding energies (kcal/mol) for the 3 drug x 4 protein docking matrix.",
    rcsv("Fig8c")[["drug", "gene", "binding_energy_kcal_mol", "GraphBAN_score", "center_x", "center_y", "center_z",
                   "size_x", "size_y", "size_z"]])
add("Fig8f", "Predicted Navitoclax-LAMB1 docked complex: PLIP-style protein-ligand contacts in the docking pose "
    ".", rcsv("Fig8d"))
add("Fig8g", "100-ns MD: protein C-alpha and ligand RMSD per saved frame (value) with 40-frame rolling mean.", rcsv("Fig8e"))
# ============================== write ==============================
os.makedirs(os.path.dirname(OUT), exist_ok=True)
index = pd.DataFrame({"Sheet": [s[0] for s in SHEETS], "Content": [s[1] for s in SHEETS],
                      "Rows": [len(s[2]) for s in SHEETS]})
HEAD = Font(bold=True, name="Arial", size=10)
with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    pd.DataFrame({"Source Data": [
        "Computational Source Data for Figures 1-8. Each sheet holds the values plotted in the named panel(s).",
        "Sheets were exported from the same result tables and code used to draw the computational panels.",
        "Experimental source data are supplied separately with the article."]}
    ).to_excel(w, sheet_name="README", index=False)
    index.to_excel(w, sheet_name="README", index=False, startrow=5)
    for name, desc, df in SHEETS:
        df.to_excel(w, sheet_name=name, index=False, startrow=2)
        ws = w.sheets[name]
        ws["A1"] = f"{name}. {desc}"; ws["A1"].font = Font(bold=True, name="Arial", size=10)
        ws["A1"].alignment = Alignment(wrap_text=False)
        for c in ws[3]: c.font = HEAD; c.fill = PatternFill("solid", fgColor="E8EEF4")
        for i, col in enumerate(df.columns, 1):
            ws.column_dimensions[get_column_letter(i)].width = min(max(len(str(col)) + 2, 10), 40)
        ws.freeze_panes = "A4"
    ws = w.sheets["README"]
    ws.column_dimensions["A"].width = 16; ws.column_dimensions["B"].width = 120
    for c in ws[6]: c.font = HEAD
print(index.to_string())
print("wrote", OUT)
