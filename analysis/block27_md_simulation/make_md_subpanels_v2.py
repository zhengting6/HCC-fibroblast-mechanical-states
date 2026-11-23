#!/usr/bin/env python3
"""
重新生成 Block27 MD 分图 (v2 风格)
- 复刻 Block27_master_figure_original.pdf 的画风：协调配色 + RMSD 双线
- 每个 panel 独立输出 PNG（不再是 4-合-1 master）
- 配色：LAMB1 protein = 黄(#f0c419) / Navitoclax pose = 蓝(#2c7fb8) /
        Rg = 橙(#e67e22) / H-bonds = 天蓝(#5dade2) / RMSF = 青绿(#16a085)
- 浅灰网格 alpha=0.3, title "A. RMSD" 简洁风
"""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

# 找根
def find_root():
    p = Path(__file__).resolve()
    for parent in [p, *p.parents]:
        if (parent / "analysis").is_dir() and (parent / "data").is_dir():
            return parent
    raise RuntimeError("project root not found")

ROOT = find_root()
B27 = ROOT / "results" / "block27_md_simulation"
OUTDIR = B27 / "figures"

# 数据
metrics = pd.read_csv(B27 / "data" / "block27_md_metrics_timeseries.tsv", sep="\t")
rmsf = pd.read_csv(B27 / "data" / "block27_residue_rmsf_contacts.tsv", sep="\t")

# 复刻原版配色
COL_PROTEIN = "#f0c419"  # 黄
COL_LIGAND  = "#2c7fb8"  # 蓝/teal
COL_RG      = "#e67e22"  # 橙
COL_HBOND   = "#5dade2"  # 天蓝
COL_RMSF    = "#16a085"  # 青绿

def save_both(fig, name):
    fig.savefig(OUTDIR / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(OUTDIR / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    print(f"  Saved: {name}.png/.pdf")

# =====================================================
# Panel v2_A: RMSD 双线（protein + ligand 同一图）— 复刻 master 风格
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 4.0))
ax.plot(metrics["time_ns"], metrics["protein_CA_RMSD_A"],
        color=COL_PROTEIN, lw=1.0, label="LAMB1 protein")
ax.plot(metrics["time_ns"], metrics["ligand_RMSD_A"],
        color=COL_LIGAND, lw=1.0, label="Navitoclax pose")
ax.set_xlabel("Time (ns)", fontsize=11)
ax.set_ylabel("RMSD (Å)", fontsize=11)
ax.set_title("A. RMSD", fontsize=12, fontweight="bold", loc="center")
ax.legend(loc="upper left", frameon=False, fontsize=9)
ax.grid(alpha=0.3)
ax.tick_params(labelsize=10)
save_both(fig, "Block27_panel_v2_A_RMSD_dualline")
plt.close(fig)

# =====================================================
# Panel v2_B: RMSF (per-residue) — 青绿色
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 4.0))
ax.plot(rmsf["residue_seq"], rmsf["RMSF_A"], color=COL_RMSF, lw=1.0)
ax.set_xlabel("Residue", fontsize=11)
ax.set_ylabel("RMSF (Å)", fontsize=11)
ax.set_title("B. RMSF", fontsize=12, fontweight="bold", loc="center")
ax.grid(alpha=0.3)
ax.tick_params(labelsize=10)
save_both(fig, "Block27_panel_v2_B_RMSF")
plt.close(fig)

# =====================================================
# Panel v2_C: Radius of gyration — 橙色
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 4.0))
ax.plot(metrics["time_ns"], metrics["Rg_A"], color=COL_RG, lw=1.0)
ax.set_xlabel("Time (ns)", fontsize=11)
ax.set_ylabel("Rg (Å)", fontsize=11)
ax.set_title("C. Radius of gyration", fontsize=12, fontweight="bold", loc="center")
ax.grid(alpha=0.3)
ax.tick_params(labelsize=10)
save_both(fig, "Block27_panel_v2_C_Rg")
plt.close(fig)

# =====================================================
# Panel v2_D: H-bonds — 天蓝
# =====================================================
fig, ax = plt.subplots(figsize=(6.5, 4.0))
hb = metrics["hbond_count"].astype(float)
ax.plot(metrics["time_ns"], hb, color=COL_HBOND, lw=0.8, alpha=0.8)
ax.set_xlabel("Time (ns)", fontsize=11)
ax.set_ylabel("Number of H-bonds", fontsize=11)
ax.set_title("D. H-bonds", fontsize=12, fontweight="bold", loc="center")
ax.grid(alpha=0.3)
ax.tick_params(labelsize=10)
save_both(fig, "Block27_panel_v2_D_Hbonds")
plt.close(fig)

print("\nDone. 4 panels (v2 master-style) generated in figures/")
