#!/usr/bin/env python3
"""replot_block27.py
Re-generates Block27 (MD simulation) master + individual panels from existing
TSV outputs (full 100 ns log + RMSF table). Does NOT rerun MD.
"""
from __future__ import annotations

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def find_project_root() -> Path:
    here = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
    for d in [here, *here.parents]:
        if (d / "analysis").is_dir() and (d / "data").is_dir():
            return d
    raise RuntimeError("Cannot find project root")


PROJECT_ROOT = find_project_root()
print("PROJECT_ROOT =", PROJECT_ROOT)

BLOCK_DIR = PROJECT_ROOT / "results" / "block27_md_simulation"
DATA_DIR = BLOCK_DIR / "data"
FIG_DIR = BLOCK_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ---- Load full 100 ns metrics ----
metrics = pd.read_csv(DATA_DIR / "block27_md_metrics_timeseries.tsv", sep="\t")
rmsf = pd.read_csv(DATA_DIR / "block27_residue_rmsf_contacts.tsv", sep="\t")
summary = pd.read_csv(DATA_DIR / "block27_full_analysis_summary.tsv", sep="\t")
summ = dict(zip(summary["metric"], summary["value"]))

PAIR_LABEL = "Navitoclax - LAMB1 complex (100 ns NPT, OpenMM AMBER ff14SB / GAFF2 / TIP3P)"

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
})


def save_both(fig, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=600, facecolor="white")
    fig.savefig(FIG_DIR / f"{stem}.pdf", facecolor="white")


# =====================================================
# Panel A: protein CA RMSD time series
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(metrics["time_ns"], metrics["protein_CA_RMSD_A"],
        color="#1f77b4", lw=1.0)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Protein C-alpha RMSD (A)")
ax.set_title("A. Protein C-alpha RMSD vs initial frame")
ax.grid(alpha=0.3)
ax.axhline(float(summ["protein_CA_RMSD_final_A"]), color="grey",
           ls="--", lw=0.8, label=f"final = {float(summ['protein_CA_RMSD_final_A']):.2f} A")
ax.legend(loc="lower right", frameon=False)
save_both(fig, "Block27_panel_A_protein_RMSD")
plt.close(fig)

# =====================================================
# Panel B: ligand RMSD time series
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(metrics["time_ns"], metrics["ligand_RMSD_A"],
        color="#d62728", lw=1.0)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Ligand heavy-atom RMSD (A)")
ax.set_title("B. Ligand RMSD (Navitoclax) vs pose0")
ax.grid(alpha=0.3)
ax.axhline(float(summ["ligand_RMSD_final_A"]), color="grey",
           ls="--", lw=0.8, label=f"final = {float(summ['ligand_RMSD_final_A']):.2f} A")
ax.legend(loc="lower right", frameon=False)
save_both(fig, "Block27_panel_B_ligand_RMSD")
plt.close(fig)

# =====================================================
# Panel C: Rg time series
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(metrics["time_ns"], metrics["Rg_A"], color="#2ca02c", lw=1.0)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Radius of gyration (A)")
ax.set_title("C. Protein radius of gyration")
ax.grid(alpha=0.3)
save_both(fig, "Block27_panel_C_Rg")
plt.close(fig)

# =====================================================
# Panel D: H-bond count time series + rolling mean
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 3.6))
hb = metrics["hbond_count"].astype(float)
ax.plot(metrics["time_ns"], hb, color="#9467bd", lw=0.6, alpha=0.5,
        label="raw")
roll = hb.rolling(window=50, min_periods=10, center=True).mean()
ax.plot(metrics["time_ns"], roll, color="#9467bd", lw=1.6,
        label="50-frame moving mean")
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Protein-ligand H-bonds")
ax.set_title("D. Protein-ligand hydrogen-bond count")
ax.grid(alpha=0.3)
ax.legend(loc="upper right", frameon=False)
save_both(fig, "Block27_panel_D_hbonds")
plt.close(fig)

# =====================================================
# Panel E: per-residue RMSF
# =====================================================
fig, ax = plt.subplots(figsize=(8, 3.6))
ax.plot(rmsf["residue_seq"], rmsf["RMSF_A"], color="#ff7f0e", lw=0.8)
ax.fill_between(rmsf["residue_seq"], 0, rmsf["RMSF_A"],
                color="#ff7f0e", alpha=0.25)
ax.set_xlabel("Residue index")
ax.set_ylabel("RMSF (A)")
ax.set_title("E. Per-residue C-alpha RMSF over 100 ns")
ax.grid(alpha=0.3)
save_both(fig, "Block27_panel_E_RMSF")
plt.close(fig)

# =====================================================
# Panel F: summary text card
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.axis("off")
lines = [
    "Block27 MD simulation summary",
    "",
    f"Complex: Navitoclax - LAMB1 (Block26 best, dG = -10.91 kcal/mol)",
    f"Mode: {summ['mode']}   Frames: {int(float(summ['n_frames']))}",
    f"Production time: {float(summ['time_end_ns']):.1f} ns",
    f"Total atoms (solvated): {int(float(summ['n_atoms'])):,}",
    f"Protein atoms: {int(float(summ['n_protein_atoms']))}",
    f"Ligand atoms:  {int(float(summ['n_ligand_atoms']))}",
    "",
    f"Final protein C-alpha RMSD: {float(summ['protein_CA_RMSD_final_A']):.2f} A",
    f"Final ligand RMSD:          {float(summ['ligand_RMSD_final_A']):.2f} A",
    f"Final Rg:                   {float(summ['Rg_final_A']):.2f} A",
    f"Final H-bond count:         {int(float(summ['hbond_count_final']))}",
    "",
    "Final-state complex PDB available at:",
    "results/block27_md_simulation/model_allatom/",
    "  block27_md_final_complex.pdb",
]
ax.text(0.02, 0.98, "\n".join(lines), ha="left", va="top",
        family="monospace", fontsize=9)
ax.set_title("F. Final-state summary", loc="left")
save_both(fig, "Block27_panel_F_summary")
plt.close(fig)

# =====================================================
# Master clean: A (protein RMSD) + B (ligand RMSD) + C (Rg) + D (Hbonds)
# =====================================================
fig, axes = plt.subplots(2, 2, figsize=(13, 8))

ax = axes[0, 0]
ax.plot(metrics["time_ns"], metrics["protein_CA_RMSD_A"], color="#1f77b4", lw=1.0)
ax.set(xlabel="Time (ns)", ylabel="Protein C-alpha RMSD (A)",
       title="A. Protein C-alpha RMSD")
ax.grid(alpha=0.3)

ax = axes[0, 1]
ax.plot(metrics["time_ns"], metrics["ligand_RMSD_A"], color="#d62728", lw=1.0)
ax.set(xlabel="Time (ns)", ylabel="Ligand RMSD (A)",
       title="B. Ligand (Navitoclax) heavy-atom RMSD")
ax.grid(alpha=0.3)

ax = axes[1, 0]
ax.plot(metrics["time_ns"], metrics["Rg_A"], color="#2ca02c", lw=1.0)
ax.set(xlabel="Time (ns)", ylabel="Rg (A)",
       title="C. Protein radius of gyration")
ax.grid(alpha=0.3)

ax = axes[1, 1]
ax.plot(metrics["time_ns"], hb, color="#9467bd", lw=0.5, alpha=0.4)
ax.plot(metrics["time_ns"], roll, color="#9467bd", lw=1.6,
        label="50-frame mean")
ax.set(xlabel="Time (ns)", ylabel="H-bond count",
       title="D. Protein-ligand H-bonds")
ax.grid(alpha=0.3)
ax.legend(loc="upper right", frameon=False)

fig.suptitle(f"Block27  {PAIR_LABEL}",
             fontsize=13, fontweight="bold", y=1.00)
fig.text(0.5, 0.965,
         f"Final RMSD={float(summ['protein_CA_RMSD_final_A']):.2f} A | "
         f"ligand RMSD={float(summ['ligand_RMSD_final_A']):.2f} A | "
         f"Rg={float(summ['Rg_final_A']):.2f} A | "
         f"H-bonds={int(float(summ['hbond_count_final']))}",
         ha="center", fontsize=9, color="grey")
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_both(fig, "Block27_master_clean")
plt.close(fig)

print(f"Block27 replot done. Outputs in: {FIG_DIR}")
