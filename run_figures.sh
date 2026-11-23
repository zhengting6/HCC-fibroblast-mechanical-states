#!/usr/bin/env bash
# Rebuild the eight main figures and the eight supplementary figures from the
# analysis outputs in results/.
#
#   LIHC_ROOT=. ./run_figures.sh
#
# LIHC_ROOT is the directory that holds results/block*/ (the analysis outputs
# that analysis/ writes). Everything else is relative to this file.
#
# The figures are built in three stages, and the order matters:
#
#   1. panel scripts   - one plot per panel, written to figures/main_figures/
#                        and figures/supplementary_figures/ as .svg + .pdf + .png
#   2. assemble        - figures/code_main_figures/assemble_figures.py places the
#                        panels on a 180 mm page using figures/panel_manifest.json
#                        and the row layout in that script, and writes
#                        figures/assembled_figures/Figure*.svg/.pdf/.png
#   3. export          - export_panels.py writes one file per panel under
#                        figures/panels_by_figure/, named by its final figure and
#                        letter, and build_pptx.py lays the same panels out in an
#                        editable PowerPoint file per figure.
#
# Some panels carry a title that is added to the panel file after it is drawn;
# reapply_titles.py puts those back and must run after any panel script.
set -euo pipefail
cd "$(dirname "$0")"
export LIHC_ROOT="${LIHC_ROOT:-.}"
PY="${PYTHON:-python3}"
FIG="figures/code_main_figures"
SUP="figures/code_supplementary_figures"

echo "== 1/4  panels drawn by the supplementary scripts (sources for several main panels)"
Rscript "$SUP/export_S8_timeROC_curves.R"
for n in 1 2 3 4 5 6 7 8 9 10 13 14 15 16 17; do
  "$PY" "$SUP/Supplementary_Figure_${n}.py"
done
Rscript "$SUP/Supplementary_Figures_11_12.R"

echo "== 2/4  panels drawn for the current figures"
Rscript "$FIG/Figure3_source.R"
Rscript "$FIG/Figure6_source.R"
Rscript "$FIG/Figure7_wetlab_source.R"
Rscript "$FIG/Figure8_source.R"
Rscript "$FIG/Figure_enrichment.R"
for f in "$FIG"/PANEL_FIX*.R "$FIG"/Figure3e_sender_lollipop.R \
         "$FIG"/Figure3g_metabolism_heatmap.R \
         "$FIG"/Figure3h_differential_metabolism.R \
         "$FIG"/Figure8d_docking_lollipop.R "$FIG"/Figure8g_PLIP_contacts.R \
         "$FIG"/Figure8_violin_panels.R "$FIG"/PANEL_NEW.R; do
  Rscript "$f"
done
# docking renders need PyMOL and AutoDock Vina output; skipped when PyMOL is absent
"$PY" "$FIG/render_docking_pymol.py" || echo "   (skipped: PyMOL not available)"
"$PY" "$FIG/PANEL_docking.py"     || echo "   (skipped: docking renders missing)"
"$PY" "$FIG/PANEL_md_grid.py"
"$PY" "$FIG/panel_fixups.py"
"$PY" "$FIG/reapply_titles.py"

echo "== 3/4  assemble the 16 figures"
"$PY" "$FIG/assemble_figures.py"

echo "== 4/4  per-panel files, editable decks and Source Data"
"$PY" "$FIG/export_panels.py"
"$PY" "$FIG/build_pptx.py"
Rscript source_data/export_source_data_R_panels.R
"$PY" source_data/build_source_data.py
Rscript "$FIG/export_source_data_missing_panels.R"
"$PY" "$FIG/build_source_data_promoted.py"
"$PY" "$FIG/merge_source_data_sheets.py"

echo
echo "Checks:"
"$PY" "$FIG/audit_figures.py"       || true
"$PY" "$FIG/reapply_titles.py" --check || true
echo "Done. Figures in figures/assembled_figures/, panels in figures/panels_by_figure/."
