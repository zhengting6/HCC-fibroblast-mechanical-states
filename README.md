# Fibroblast mechanical states in hepatocellular carcinoma — analysis code

The repository contains (i) the 30 analysis modules ("blocks") that generate every result table used in the paper,
(ii) the scripts that draw the main and supplementary figures from those tables, and (iii) the scripts that build the
Source Data file. Raw data are public and are **not** redistributed here; see *Data* below.

---

## Repository layout

```
analysis/blockNN_<name>/         one folder per analysis module (R / Python); each writes to results/blockNN_<name>/
figures/code_main_figures/       the panel scripts, the assembler and the export tools for the current figures
figures/code_supplementary_figures/  older panel scripts that still draw source panels used by the current figures
figures/panel_manifest.json      which panel file is which letter of which main figure
figures/structural_src/          PyMOL rendering of the docked Navitoclax-LAMB1 complex
figures/wetlab_src/              wet-lab image panels shown in Figure 7 and Figure 8h-j
source_data/                     builds computational Source Data sheets from plotted values
data/mrg_panel/                  910-gene mechanical-force gene panel (Supplementary Table 1)
environment/                     software versions (R packages, Python environments, requirements.txt)
run_figures.sh                   regenerates all 16 figures, the per-panel files and the Source Data file
```

Running `run_figures.sh` creates four directories under `figures/`:

```
figures/main_figures/            panel files for the main figures, as drawn
figures/supplementary_figures/   panel files for the supplementary figures, as drawn
figures/assembled_figures/       the 16 composed figures (.svg, .pdf, .png) - these are the submitted files
figures/panels_by_figure/        every panel again, renamed by its final figure and letter
```

The article has **eight main figures and eight supplementary figures**. The mapping from generated panel
files to final figure letters is recorded in `figures/panel_manifest.json`; supplementary-figure mappings
are defined in `figures/code_main_figures/assemble_figures.py`.

All scripts take their paths from `LIHC_ROOT`, the directory that holds `results/` (default `.`). No absolute path
appears anywhere in the code.

## Analysis modules and the figure panels they support

| Block | Analysis | Main figure | Supplementary |
|---|---|---|---|
| 01 | scRNA-seq QC, Harmony integration, annotation (GSE149614) | 1 | S1 |
| 02 | scPagwas GWAS-informed trait-relevance score (TRS) | 1 | S1 |
| 03 | Five-algorithm mechanical activity scoring; key-cell nomination | 1 | S1 |
| 04 | Fibroblast LMS/MMS/HMS partition, Ro/e, MiloR, HMS-vs-LMS DEG | 2 | S3 |
| 05 | CytoTRACE2; Monocle2 DDRTree + MST pseudotime | 2 | S3 |
| 06 | State-resolved CellChat | 3 | — |
| 07 | scMetabolism | 3 | — |
| 08 | State-abundance survival (TCGA-LIHC) | — | S3 |
| 09 | Visium QC and clustering (HRA000437) | — | S2 |
| 10 | cell2location deconvolution | 4 | — |
| 11 | stLearn spatial pseudotime | 4 | — |
| 12 | hdWGCNA HMS-associated modules | 5 | S4 |
| 13 | Four-way candidate intersection; external expression validation | 5 | — |
| 14 | GO/KEGG over-representation | 5 | — |
| 15 | 101 survival-model configurations; selected random survival forest | 5 | S4 |
| 16 | Literature C-index reference | — | S4 |
| 17 | Gene/risk clinical associations | — | S5 |
| 18 | Multivariable Cox, nomogram, calibration, time-dependent ROC | 6 | — |
| 19 | Single-gene and risk-group GSEA | 6 | S5 |
| 20 | GSVA | 6 | S5 |
| 21 | CIBERSORT / ESTIMATE | 6 | S5 |
| 22 | Immune checkpoints; TIP cancer-immunity cycle | 6 | S5 |
| 23 | Somatic mutation / TMB | 6 | S5, S6 |
| 24 | oncoPredict drug sensitivity (GDSC2) | 8 | S6 |
| 25 | GraphBAN drug–target screening | 8 | S6, S7 |
| 26 | AutoDock Vina docking; PLIP contacts | 8 | S7 |
| 27 | 100-ns OpenMM molecular dynamics | 8 | S7 |
| 28 | Expression of the four genes across cells, states, pseudotime, space | 5 | — |
| 29 | scTenifoldKnk / Geneformer virtual perturbation | 7 | S7 |
| 30 | Two-sample Mendelian randomization | — | S8 |

Figure references are given at figure level and follow the current eight-plus-eight numbering. Which panel
letter a given file becomes is recorded in `figures/panel_manifest.json` for the main figures and in the
`SUPP` table in `figures/code_main_figures/assemble_figures.py` for the supplementary figures.

Blocks are run in numerical order; each reads the outputs of earlier blocks from `results/`.

## Data

Place the public inputs under `data/` (and reference resources under `external/` and `resources/`):

| Dataset | Source | Expected location |
|---|---|---|
| scRNA-seq, GSE149614 (count matrix + metadata) | NCBI GEO | `data/single_cell_gse149614/` |
| Visium, HRA000437 (12 sections, Space Ranger output) | GSA-Human (NGDC) | `data/spatial_hcc_hra000437/processed/` |
| TCGA-LIHC RNA-seq, clinical, masked somatic MAF | NCI GDC | `data/tcga_lihc/` |
| GSE14520, GSE76427, GSE54236 | NCBI GEO | `data/gse14520/`, `data/gse76427/`, `data/gse54236/` |
| HCC GWAS ieu-b-4953 (VCF) | IEU OpenGWAS | `data/gwas/` |
| eQTLGen Phase I cis-eQTLs | eQTLGen (queried via MOLGENIS API in block 30) | — |
| GTEx v8 eGenes | GTEx Portal API v2 | — |
| GDSC2 expression and response (oncoPredict) | oncoPredict OSF repository | `data/drug_sensitivity/` |
| MSigDB gene sets (v2023.1.Hs), TIP signatures | MSigDB; TIP | `external/msigdb/`, `external/TIP_signature_annotation.txt` |
| CIBERSORT LM22 signature | CIBERSORT (Newman et al., 2015) | `resources/cibersort/` |
| 1000 Genomes EUR LD reference | 1000 Genomes Phase 3 | `resources/ld_reference/` |
| Mechanical-force gene panel | this study (included) | `data/mrg_panel/` |

## Software

* R 4.5.3 — package versions in `environment/R_packages.tsv`.
* Python 3.11–3.13 in separate environments (single-cell/figures, GraphBAN, docking/MD) — see `environment/python_environments.md`.
* Block 27 (100-ns molecular dynamics) was run with OpenMM on a CUDA GPU host; the remaining analyses run on a workstation.
* `figures/code_main_figures/Figure3_source.R` converts SVG to PDF with LibreOffice (`soffice`); without it, PNG and SVG are still written.
* Python package versions for the figure environment are pinned in `environment/requirements.txt`.
* The docking renders need PyMOL and the AutoDock Vina poses from block 26; `run_figures.sh` skips those two steps and keeps going if PyMOL is absent.

## Reproducing the figures and Source Data

With `results/` populated by the analysis blocks:

```bash
export LIHC_ROOT=.
bash run_figures.sh
```

This regenerates the panel files, the 16 composed figures in `figures/assembled_figures/`, the per-panel files in
`figures/panels_by_figure/`, one editable PowerPoint per figure in `figures/editable_pptx/`, and the Source Data
computational Source Data workbook. Experimental source data are supplied separately with the article.
Order matters in three places, and the script handles all three: `export_S8_timeROC_curves.R` must run
before the Supplementary Figure scripts, `reapply_titles.py` after every panel script (eleven panels carry a title
that is written into the panel file after it is drawn), and `export_source_data_R_panels.R` before
`build_source_data.py`.

The computational Source Data workbook is written in four steps, in this order:

```bash
Rscript source_data/export_source_data_R_panels.R                         # csv_R/
python3 source_data/build_source_data.py                                  # creates the workbook
Rscript figures/code_main_figures/export_source_data_missing_panels.R    # csv_R_extra/
python3 figures/code_main_figures/build_source_data_promoted.py          # csv_R_extra/
python3 figures/code_main_figures/merge_source_data_sheets.py            # adds those sheets
```

`export_source_data_missing_panels.R` reads each panel script, redirects its graphics
writers to a capture stub and sources the rewritten copy, so the scripts build their
plot objects without writing anything; the data handed to `save_pub_r()` is then taken
straight from the plot. Sheets are named for the panel letters in
`figures/panel_manifest.json`. Five panels have no sheet because no values are plotted
in them: Figure 7d, 7f, 7g and 7i are micrographs, blots or a schematic whose
quantifications are in 7e, 7h and 7j, and Figure 8e is a structural rendering whose
coordinates are in `analysis/`.

Two checks run at the end. `audit_figures.py` reports panels whose file is not the one its script writes, panels
carrying colours the figure never declared, and non-ASCII glyphs a PDF reader may drop; `reapply_titles.py --check`
reports any panel whose title is missing.

Random seeds are fixed in the scripts (for example, bootstrap intervals use seeds 20261013 and 2026101301–03).
The figures in the published article were laid out from these outputs; panel content and values are unchanged.

## License

Code is released under the MIT License (see `LICENSE`). Third-party data and resources remain under their own terms.
