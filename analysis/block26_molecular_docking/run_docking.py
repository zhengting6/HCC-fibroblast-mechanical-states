#!/usr/bin/env python3
"""Block26: molecular docking for the Block25 GraphBAN Top3 candidates.

The specified method is AutoDock Vina docking of prognostic-gene protein structures
and key/candidate drugs. Because Block25 had no Score > 0.7 high-confidence
pairs, the project handling is to dock the GraphBAN Top3 exploratory candidates.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
import numpy as np
import pandas as pd
import requests


def find_project_root() -> Path:
    """Locate the project root from the script path, working directory, or environment."""
    candidates: list[Path] = []
    env_root = os.environ.get("LIHC_PROJECT_ROOT")
    if env_root:
        candidates.append(Path(env_root).expanduser().resolve())
    candidates.append(Path(__file__).resolve())
    candidates.append(Path.cwd().resolve())

    for candidate in candidates:
        start = candidate if candidate.is_dir() else candidate.parent
        for path in [start, *start.parents]:
            if (path / "analysis").is_dir() and (path / "data").is_dir():
                return path
    raise FileNotFoundError(
        "Could not locate project root. run from the project root "
        "or set LIHC_PROJECT_ROOT to the project directory."
    )


PROJECT_ROOT = find_project_root()
OUT_DIR = PROJECT_ROOT / "results" / "block26_molecular_docking"
DATA_DIR = OUT_DIR / "data"
FIG_DIR = OUT_DIR / "figures"
CODE_DIR = OUT_DIR / "code"
PDB_DIR = OUT_DIR / "pdb_top3"
LIGAND_DIR = OUT_DIR / "ligands_top3"
DOCK_DIR = OUT_DIR / "docking_top3"
PYMOL_DIR = OUT_DIR / "pymol_top3"

TOP3_TABLE = (
    PROJECT_ROOT
    / "results"
    / "block25_drug_gene_network"
    / "data"
    / "block25_graphban_top3_for_block26_docking.tsv"
)
TOP10_TABLE = PROJECT_ROOT / "results" / "block25_drug_gene_network" / "data" / "block25_graphban_top10_pairs.tsv"
FINAL_FEATURES_TABLE = PROJECT_ROOT / "results" / "block15_101_machine_learning" / "data" / "block15_final_model_features.tsv"

VINA_BINARY = OUT_DIR / "vina_binary"
OBABEL = shutil.which("obabel") or "/opt/homebrew/bin/obabel"

# Figure size and layout controls.
# changing output dimensions or enlarging individual panels.
FIGURE_CONFIG = {
    "fig_width": 31.0,
    "fig_height": 8.8,
    "dpi": 800,
    "width_ratios": [0.82, 0.24, 1.35, 3.35, 2.05, 2.05],
    "subplots_adjust": {"left": 0.03, "right": 0.992, "top": 0.83, "bottom": 0.15, "wspace": 0.08},
    "energy_top_n": 3,
    "overall_margin": 0.15,
    "overall_zoom": 3.35,
    "overall_backbone_width": 4.5,
    "overall_ligand_atom_size": 72,
    "overall_ligand_bond_width": 3.5,
    "binding_margin": 1.2,
    "binding_zoom": 1.92,
    "binding_protein_atom_size": 20,
    "binding_ligand_atom_size": 50,
    "binding_protein_bond_width": 1.55,
    "binding_ligand_bond_width": 2.65,
    "matrix_tick_font_size": 10,
    "matrix_value_font_size": 11,
    "matrix_title_font_size": 12,
    "plip_atom_size": 78,
    "plip_node_size": 430,
    "plip_xlim": (-1.48, 1.48),
    "plip_ylim": (-1.25, 1.20),
    "plip_node_radius_x": 1.10,
    "plip_node_radius_y": 0.92,
    "output_basename": "Block26_master_figure",
}

GENE_INFO = {
    "VEGFA": {
        "uniprot_id": "P15692",
        "structure_kind": "RCSB_PDB",
        "pdb_id": "1VPF",
        "chains": ["A"],
        "structure_note": "RCSB experimental VEGFA structure; chain A extracted.",
    },
    "LAMB1": {
        "uniprot_id": "P07942",
        "structure_kind": "RCSB_PDB",
        "pdb_id": "8DMK",
        "chains": ["B"],
        "structure_note": "RCSB experimental cryo-EM structure; LAMB1 chain B extracted.",
    },
    "RAC1": {
        "uniprot_id": "P63000",
        "structure_kind": "RCSB_PDB",
        "pdb_id": "1MH1",
        "chains": ["A"],
        "structure_note": "RCSB experimental RAC1 structure; chain A extracted.",
    },
    "PLOD1": {
        "uniprot_id": "Q02809",
        "structure_kind": "AlphaFold_DB_fallback",
        "pdb_id": "AF-Q02809-F1",
        "chains": None,
        "structure_note": "No RCSB experimental PDB entry was found for UniProt Q02809/PLOD1; AlphaFold DB PDB was used for docking feasibility.",
    },
    "ITGA2": {
        "uniprot_id": "P17301",
        "structure_kind": "RCSB_PDB",
        "pdb_id": "1AOX",
        "chains": ["A"],
        "structure_note": "RCSB experimental ITGA2 integrin alpha-2 I-domain structure; chain A extracted.",
    },
}


def mkdirs() -> None:
    for d in [DATA_DIR, FIG_DIR, CODE_DIR, PDB_DIR, LIGAND_DIR, DOCK_DIR, PYMOL_DIR]:
        d.mkdir(parents=True, exist_ok=True)
    for path in FIG_DIR.glob("*"):
        if path.is_file():
            path.unlink()


def download_text(url: str, path: Path, timeout: int = 60) -> None:
    if path.exists() and path.stat().st_size > 0:
        return
    response = requests.get(url, timeout=timeout)
    response.raise_for_status()
    path.write_text(response.text, encoding="utf-8")


def download_binary(url: str, path: Path, timeout: int = 60) -> None:
    if path.exists() and path.stat().st_size > 0:
        return
    response = requests.get(url, timeout=timeout)
    response.raise_for_status()
    path.write_bytes(response.content)


def extract_pdb_chains(src: Path, dst: Path, chains: list[str] | None = None) -> None:
    selected = set(chains or [])
    kept: list[str] = []
    with src.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("ATOM"):
                if not selected or line[21].strip() in selected:
                    kept.append(line)
            elif line.startswith("TER"):
                if kept and (not selected or line[21].strip() in selected):
                    kept.append(line)
    if not kept:
        raise RuntimeError(f"No ATOM records were retained from {src} for chains={chains}")
    dst.write_text("".join(kept) + "END\n", encoding="utf-8")


def download_gene_structure(gene: str) -> dict[str, str]:
    info = GENE_INFO[gene]
    raw_path = PDB_DIR / f"{gene}_{info['pdb_id']}_raw.pdb"
    clean_path = PDB_DIR / f"{gene}_{info['pdb_id']}_clean.pdb"

    if raw_path.exists() and raw_path.stat().st_size > 0:
        pass
    elif info["structure_kind"] == "RCSB_PDB":
        url = f"https://files.rcsb.org/download/{info['pdb_id']}.pdb"
        download_text(url, raw_path, timeout=90)
    else:
        api_url = f"https://www.alphafold.ebi.ac.uk/api/prediction/{info['uniprot_id']}"
        api_response = requests.get(api_url, timeout=60)
        api_response.raise_for_status()
        url = api_response.json()[0]["pdbUrl"]
        download_text(url, raw_path, timeout=90)
    extract_pdb_chains(raw_path, clean_path, info["chains"])
    return {
        "gene": gene,
        "uniprot_id": info["uniprot_id"],
        "structure_kind": info["structure_kind"],
        "structure_id": info["pdb_id"],
        "chains": ",".join(info["chains"] or ["all"]),
        "structure_note": info["structure_note"],
        "raw_pdb": str(raw_path),
        "clean_pdb": str(clean_path),
    }


def download_ligand(drug: str, cid: int) -> dict[str, str]:
    sdf_path = LIGAND_DIR / f"{drug}_{cid}.sdf"
    url_3d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
    url_2d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=2d"
    source = "PubChem_3D_SDF"
    try:
        download_binary(url_3d, sdf_path, timeout=90)
    except Exception:
        download_binary(url_2d, sdf_path, timeout=90)
        source = "PubChem_2D_SDF_obabel_gen3d"
    return {"drug": drug, "cid": str(cid), "ligand_source": source, "sdf": str(sdf_path)}


def run_command(command: list[str], log_path: Path | None = None) -> subprocess.CompletedProcess:
    result = subprocess.run(command, capture_output=True, text=True)
    if log_path is not None:
        log_path.write_text(
            "$ " + " ".join(command) + "\n\nSTDOUT:\n" + result.stdout + "\nSTDERR:\n" + result.stderr,
            encoding="utf-8",
        )
    if result.returncode != 0:
        message = result.stderr.strip() or result.stdout.strip()
        raise RuntimeError(f"Command failed: {' '.join(command)}\n{message}")
    return result


def prepare_receptor(gene: str, clean_pdb: Path) -> Path:
    pdbqt = DOCK_DIR / f"{gene}_receptor.pdbqt"
    run_command([OBABEL, str(clean_pdb), "-O", str(pdbqt), "-xr", "-h"], DOCK_DIR / f"{gene}_receptor_obabel.log")
    return pdbqt


def prepare_ligand(drug: str, sdf: Path) -> Path:
    pdbqt = DOCK_DIR / f"{drug}_ligand.pdbqt"
    # PubChem 3D SDF coordinates are retained; regenerating 3D conformers would
    # make repeated Vina runs drift despite a fixed Vina seed.
    run_command([OBABEL, str(sdf), "-O", str(pdbqt), "-h"], DOCK_DIR / f"{drug}_ligand_obabel.log")
    return pdbqt


def read_atom_coordinates(pdb_path: Path) -> list[tuple[float, float, float]]:
    coords = []
    with pdb_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("ATOM"):
                try:
                    coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                except ValueError:
                    continue
    if not coords:
        raise RuntimeError(f"No coordinates found in {pdb_path}")
    return coords


def docking_box(clean_pdb: Path) -> dict[str, float]:
    coords = read_atom_coordinates(clean_pdb)
    xs, ys, zs = zip(*coords)
    mins = [min(xs), min(ys), min(zs)]
    maxs = [max(xs), max(ys), max(zs)]
    center = [(a + b) / 2.0 for a, b in zip(mins, maxs)]
    raw_size = [(b - a) + 8.0 for a, b in zip(mins, maxs)]
    # Blind docking over very large proteins becomes unstable/slow. The box is
    # centered on the selected protein structure and capped for tractable Vina runs.
    size = [min(48.0, max(24.0, s)) for s in raw_size]
    return {
        "center_x": center[0],
        "center_y": center[1],
        "center_z": center[2],
        "size_x": size[0],
        "size_y": size[1],
        "size_z": size[2],
        "raw_size_x": raw_size[0],
        "raw_size_y": raw_size[1],
        "raw_size_z": raw_size[2],
    }


def parse_vina_energy(text: str) -> float | None:
    for line in text.splitlines():
        match = re.match(r"^\s*1\s+(-?\d+(?:\.\d+)?)\s+", line)
        if match:
            return float(match.group(1))
    matches = re.findall(r"^\s*\d+\s+(-?\d+(?:\.\d+)?)\s+", text, flags=re.MULTILINE)
    if matches:
        return min(float(x) for x in matches)
    return None


def run_vina(pair: pd.Series, receptor_pdbqt: Path, ligand_pdbqt: Path, box: dict[str, float]) -> dict[str, object]:
    gene = str(pair["gene"])
    drug = str(pair["drug_base"])
    task = f"{drug}_{gene}"
    out_pdbqt = DOCK_DIR / f"{task}_docked.pdbqt"
    log_path = DOCK_DIR / f"{task}_vina.log"
    out_pdb = DOCK_DIR / f"{task}_docked.pdb"

    if out_pdbqt.exists() and out_pdb.exists() and log_path.exists():
        log_text = log_path.read_text(encoding="utf-8", errors="ignore")
        energy = parse_vina_energy(log_text)
        if energy is not None:
            return {
                "rank_from_block25": int(pair["rank_from_block25"]),
                "drug": drug,
                "gene": gene,
                "GraphBAN_score": float(pair.get("GraphBAN_score", np.nan)),
                "binding_energy_kcal_mol": energy,
                "docked_pdbqt": str(out_pdbqt),
                "docked_pdb": str(out_pdb),
                "vina_log": str(log_path),
                **box,
            }

    binary = str(VINA_BINARY if VINA_BINARY.exists() else (shutil.which("vina") or "vina"))
    command = [
        binary,
        "--receptor",
        str(receptor_pdbqt),
        "--ligand",
        str(ligand_pdbqt),
        "--center_x",
        f"{box['center_x']:.3f}",
        "--center_y",
        f"{box['center_y']:.3f}",
        "--center_z",
        f"{box['center_z']:.3f}",
        "--size_x",
        f"{box['size_x']:.3f}",
        "--size_y",
        f"{box['size_y']:.3f}",
        "--size_z",
        f"{box['size_z']:.3f}",
        "--exhaustiveness",
        "8",
        "--seed",
        "20260511",
        "--num_modes",
        "9",
        "--out",
        str(out_pdbqt),
    ]
    result = run_command(command, log_path)
    energy = parse_vina_energy(result.stdout + "\n" + result.stderr)
    if energy is None:
        raise RuntimeError(f"Could not parse Vina energy for {task}; see {log_path}")

    run_command([OBABEL, str(out_pdbqt), "-O", str(out_pdb)], DOCK_DIR / f"{task}_pose_obabel.log")
    return {
        "rank_from_block25": int(pair["rank_from_block25"]),
        "drug": drug,
        "gene": gene,
        "GraphBAN_score": float(pair.get("GraphBAN_score", np.nan)),
        "binding_energy_kcal_mol": energy,
        "docked_pdbqt": str(out_pdbqt),
        "docked_pdb": str(out_pdb),
        "vina_log": str(log_path),
        **box,
    }


def write_pymol_scripts(results: pd.DataFrame, structure_meta: pd.DataFrame) -> None:
    clean_by_gene = dict(zip(structure_meta["gene"], structure_meta["clean_pdb"]))
    for _, row in results.iterrows():
        task = f"{row['drug']}_{row['gene']}"
        pml_path = PYMOL_DIR / f"{task}.pml"
        pml = f"""reinitialize
load {clean_by_gene[row['gene']]}, receptor
load {row['docked_pdb']}, ligand
hide everything
show cartoon, receptor
color slate, receptor
show sticks, ligand
color firebrick, ligand
bg_color white
set ray_opaque_background, off
zoom ligand, 12
png {PYMOL_DIR / (task + '.png')}, width=1800, height=1400, dpi=300, ray=1
"""
        pml_path.write_text(pml, encoding="utf-8")


def build_matrix_candidate_pairs(top10: pd.DataFrame) -> pd.DataFrame:
    if FINAL_FEATURES_TABLE.exists():
        genes = pd.read_csv(FINAL_FEATURES_TABLE, sep="\t")["gene_symbol"].astype(str).tolist()
    else:
        genes = list(dict.fromkeys(top10["gene"].astype(str)))
    genes = [g for g in genes if g in GENE_INFO]

    drug_meta = top10.drop_duplicates("drug_base").head(3).copy()
    graphban_lookup = {
        (str(row["drug_base"]), str(row["gene"])): float(row["GraphBAN_score"])
        for _, row in top10.iterrows()
        if pd.notna(row.get("GraphBAN_score"))
    }
    rows: list[dict[str, object]] = []
    rank = 1
    for _, drug_row in drug_meta.iterrows():
        for gene in genes:
            row = drug_row.to_dict()
            row["gene"] = gene
            row["uniprot_id"] = GENE_INFO[gene]["uniprot_id"]
            row["rank_from_block25"] = rank
            row["GraphBAN_score"] = graphban_lookup.get((str(drug_row["drug_base"]), gene), np.nan)
            rows.append(row)
            rank += 1
    return pd.DataFrame(rows)


def parse_pdb_atoms(path: Path, ligand_only: bool = False, protein_only: bool = False) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            resn = line[17:20].strip()
            is_ligand = resn in {"UNL", "LIG"} or (line.startswith("HETATM") and resn not in {"HOH", "WAT"})
            if ligand_only and not is_ligand:
                continue
            if protein_only and is_ligand:
                continue
            try:
                rows.append(
                    {
                        "serial": int(line[6:11]),
                        "record": line[:6].strip(),
                        "atom": line[12:16].strip(),
                        "resn": resn,
                        "chain": line[21].strip() or "A",
                        "resi": int(line[22:26]),
                        "x": float(line[30:38]),
                        "y": float(line[38:46]),
                        "z": float(line[46:54]),
                        "element": (line[76:78].strip() or line[12:14].strip()[0]).upper(),
                    }
                )
            except ValueError:
                continue
    return pd.DataFrame(rows)


def best_pair_context(results: pd.DataFrame, structure_meta: pd.DataFrame) -> tuple[pd.Series, Path, Path, pd.DataFrame, pd.DataFrame]:
    best = results.sort_values("binding_energy_kcal_mol").iloc[0]
    clean_by_gene = dict(zip(structure_meta["gene"], structure_meta["clean_pdb"]))
    protein_path = Path(clean_by_gene[best["gene"]])
    ligand_path = Path(best["docked_pdb"])
    protein_atoms = parse_pdb_atoms(protein_path, protein_only=True)
    ligand_atoms = parse_pdb_atoms(ligand_path, ligand_only=True)
    return best, protein_path, ligand_path, protein_atoms, ligand_atoms


def find_interactions(protein_atoms: pd.DataFrame, ligand_atoms: pd.DataFrame) -> pd.DataFrame:
    if protein_atoms.empty or ligand_atoms.empty:
        return pd.DataFrame()
    protein = protein_atoms[protein_atoms["element"] != "H"].copy()
    ligand = ligand_atoms[ligand_atoms["element"] != "H"].copy()
    if protein.empty or ligand.empty:
        protein = protein_atoms.copy()
        ligand = ligand_atoms.copy()
    rows = []
    polar = {"N", "O", "S"}
    for _, pa in protein.iterrows():
        pcoord = np.array([pa.x, pa.y, pa.z], dtype=float)
        for _, la in ligand.iterrows():
            lcoord = np.array([la.x, la.y, la.z], dtype=float)
            dist = float(np.linalg.norm(pcoord - lcoord))
            interaction = None
            if pa.element in polar and la.element in polar and dist <= 3.5:
                interaction = "hydrogen bond"
            elif pa.element == "C" and la.element == "C" and dist <= 4.0:
                interaction = "hydrophobic contact"
            elif dist <= 3.6:
                interaction = "close contact"
            if interaction:
                rows.append(
                    {
                        "residue": f"{pa.resn}{pa.resi}",
                        "chain": pa.chain,
                        "protein_atom": pa.atom,
                        "ligand_atom": la.atom,
                        "protein_element": pa.element,
                        "ligand_element": la.element,
                        "distance_angstrom": dist,
                        "interaction_type": interaction,
                        "protein_x": pa.x,
                        "protein_y": pa.y,
                        "protein_z": pa.z,
                        "ligand_x": la.x,
                        "ligand_y": la.y,
                        "ligand_z": la.z,
                    }
                )
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df.sort_values("distance_angstrom")
    return df.drop_duplicates(["residue", "interaction_type"]).head(24).reset_index(drop=True)


def add_panel_label(ax, label: str, x: float = -0.08, y: float = 1.08, fontsize: int = 18) -> None:
    text_func = ax.text2D if hasattr(ax, "text2D") else ax.text
    text_func(x, y, label, transform=ax.transAxes, fontsize=fontsize, fontweight="bold", ha="left", va="top", color="black")


def clean_3d_axis(ax) -> None:
    ax.set_axis_off()
    ax.set_facecolor("white")
    ax.grid(False)
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False


def set_axes_around(ax, coords: np.ndarray, margin: float = 4.0, zoom: float = 1.0) -> None:
    coords = np.asarray(coords, dtype=float)
    coords = coords[np.isfinite(coords).all(axis=1)]
    if coords.size == 0:
        return
    mins = coords.min(axis=0)
    maxs = coords.max(axis=0)
    center = (mins + maxs) / 2.0
    radius = max(float(np.max(maxs - mins)) / 2.0 + margin, 3.0)
    ax.set_xlim(center[0] - radius, center[0] + radius)
    ax.set_ylim(center[1] - radius, center[1] + radius)
    ax.set_zlim(center[2] - radius, center[2] + radius)
    try:
        ax.set_box_aspect((1, 1, 1), zoom=zoom)
    except Exception:
        pass


def element_color(element: str, ligand: bool = False) -> str:
    element = str(element).upper()
    if element == "O":
        return "#ef4444"
    if element == "N":
        return "#2563eb"
    if element == "S":
        return "#f59e0b"
    if element in {"CL", "F", "BR", "I"}:
        return "#22c55e"
    if element == "H":
        return "#d1d5db"
    return "#d98c30" if ligand else "#2b83ba"


def parse_conect_bonds(path: Path, atom_serials: set[int]) -> list[tuple[int, int]]:
    bonds: set[tuple[int, int]] = set()
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("CONECT"):
                continue
            try:
                src = int(line[6:11])
            except ValueError:
                continue
            if src not in atom_serials:
                continue
            for start in range(11, len(line), 5):
                chunk = line[start : start + 5].strip()
                if not chunk:
                    continue
                try:
                    dst = int(chunk)
                except ValueError:
                    continue
                if dst in atom_serials and src != dst:
                    bonds.add(tuple(sorted((src, dst))))
    return sorted(bonds)


def infer_residue_bonds(atoms: pd.DataFrame) -> list[tuple[int, int]]:
    if atoms.empty:
        return []
    heavy = atoms[atoms["element"] != "H"].copy()
    bonds: set[tuple[int, int]] = set()
    for _, group in heavy.groupby(["chain", "resi"]):
        records = group.to_dict("records")
        for i, a in enumerate(records):
            acoord = np.array([a["x"], a["y"], a["z"]], dtype=float)
            for b in records[i + 1 :]:
                bcoord = np.array([b["x"], b["y"], b["z"]], dtype=float)
                dist = float(np.linalg.norm(acoord - bcoord))
                max_dist = 2.2 if "S" in {a["element"], b["element"]} else 1.9
                if 0.9 <= dist <= max_dist:
                    bonds.add(tuple(sorted((int(a["serial"]), int(b["serial"])))))
    return sorted(bonds)


def draw_3d_bonds(
    ax,
    atoms: pd.DataFrame,
    bonds: list[tuple[int, int]],
    color: str | None = None,
    linewidth: float = 1.8,
    alpha: float = 0.95,
    ligand: bool = False,
) -> None:
    if atoms.empty or not bonds:
        return
    by_serial = atoms.set_index("serial")
    for a, b in bonds:
        if a not in by_serial.index or b not in by_serial.index:
            continue
        p = by_serial.loc[a]
        q = by_serial.loc[b]
        c = color or (element_color(p.element, ligand=ligand) if p.element == q.element else "#555555")
        ax.plot([p.x, q.x], [p.y, q.y], [p.z, q.z], color=c, linewidth=linewidth, alpha=alpha, solid_capstyle="round")


def draw_3d_atoms(ax, atoms: pd.DataFrame, ligand: bool = False, size: float = 16, alpha: float = 0.95) -> None:
    if atoms.empty:
        return
    heavy = atoms[atoms["element"] != "H"].copy()
    colors = [element_color(e, ligand=ligand) for e in heavy["element"]]
    ax.scatter(heavy["x"], heavy["y"], heavy["z"], s=size, c=colors, edgecolors="white", linewidths=0.25, alpha=alpha, depthshade=False)


def draw_energy_panel(ax, results: pd.DataFrame, max_pairs: int = 3) -> None:
    plot_df = results.sort_values("binding_energy_kcal_mol", ascending=True).head(max_pairs).copy()
    plot_df["rank"] = np.arange(1, len(plot_df) + 1)
    labels = plot_df["drug"] + "\n" + plot_df["gene"]
    colors = ["#b2182b", "#ef8a62", "#67a9cf"][: len(plot_df)]
    ax.vlines(plot_df["rank"], 0, plot_df["binding_energy_kcal_mol"], color="#d1d5db", linewidth=2.2, zorder=1)
    ax.scatter(
        plot_df["rank"],
        plot_df["binding_energy_kcal_mol"],
        s=[220, 180, 160][: len(plot_df)],
        c=colors,
        edgecolors="white",
        linewidths=1.2,
        zorder=3,
    )
    for _, row in plot_df.iterrows():
        ax.text(
            row["rank"],
            row["binding_energy_kcal_mol"] - 0.28,
            f"{row['binding_energy_kcal_mol']:.2f}",
            ha="center",
            va="top",
            fontsize=8.8,
            weight="bold",
            color="#111827",
        )
    ax.set_xticks(plot_df["rank"])
    ax.set_xticklabels(labels, fontsize=7.2, weight="bold")
    ax.set_xlim(0.55, len(plot_df) + 0.45)
    ymin = min(plot_df["binding_energy_kcal_mol"]) - 0.75
    ymax = -7.0
    ax.set_ylim(ymin, ymax)
    ax.axhline(0, color="#111827", linewidth=0.9)
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_ylabel("Binding energy (kcal/mol)", weight="bold", fontsize=8)
    ax.set_title("Top3 docking binding energy", fontsize=9.8, weight="bold", pad=5)
    ax.text(0.02, 0.04, "Lower = stronger", transform=ax.transAxes, fontsize=6.6, color="#555555")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    add_panel_label(ax, "A", x=-0.13, y=1.08, fontsize=15)


def draw_docking_matrix(ax, results: pd.DataFrame) -> None:
    cfg = FIGURE_CONFIG
    rank_df = results.sort_values("rank_from_block25")
    drugs = sorted(rank_df["drug"].astype(str).unique())
    genes = sorted(rank_df["gene"].astype(str).unique())
    matrix = (
        results.pivot_table(index="gene", columns="drug", values="binding_energy_kcal_mol", aggfunc="min")
        .reindex(index=genes, columns=drugs)
    )
    masked = np.ma.masked_invalid(matrix.values.astype(float))
    cmap = LinearSegmentedColormap.from_list("block26_red", ["#fff5f0", "#fcbba1", "#fb6a4a", "#cb181d", "#67000d"])
    cmap.set_bad("#f3f4f6")
    vmin = math.floor(float(np.nanmin(matrix.values)) * 2) / 2 - 0.1
    vmax = math.ceil(float(np.nanmax(matrix.values)) * 2) / 2 + 0.1
    im = ax.imshow(masked, cmap=cmap, vmin=vmax, vmax=vmin, aspect="auto")
    ax.set_xticks(range(len(drugs)))
    ax.set_xticklabels(drugs, rotation=35, ha="right", fontsize=cfg["matrix_tick_font_size"], weight="bold")
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=cfg["matrix_tick_font_size"], weight="bold")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            val = matrix.iloc[i, j]
            if pd.notna(val):
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=cfg["matrix_value_font_size"], weight="bold")
            else:
                ax.text(j, i, "NA", ha="center", va="center", fontsize=cfg["matrix_tick_font_size"], color="#9ca3af", weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title("Docking score matrix", fontsize=cfg["matrix_title_font_size"], weight="bold", pad=5)
    ax.set_xticks(np.arange(-0.5, len(drugs), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.6)
    ax.tick_params(which="minor", bottom=False, left=False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Vina score", fontsize=9, weight="bold")
    cbar.ax.tick_params(labelsize=9)
    add_panel_label(ax, "B", x=-0.21, y=1.08, fontsize=15)


def draw_overall_structure(ax, best: pd.Series, ligand_path: Path, protein_atoms: pd.DataFrame, ligand_atoms: pd.DataFrame) -> None:
    cfg = FIGURE_CONFIG
    ca = protein_atoms[protein_atoms["atom"] == "CA"].copy()
    if ca.empty:
        ca = protein_atoms.iloc[:: max(1, len(protein_atoms) // 600)].copy()
    ax.plot(ca["x"], ca["y"], ca["z"], color="#7570f5", linewidth=cfg["overall_backbone_width"], alpha=0.42)
    ax.plot(ca["x"], ca["y"], ca["z"], color="#3b49c4", linewidth=1.35, alpha=0.68)
    ligand_heavy = ligand_atoms[ligand_atoms["element"] != "H"].copy()
    ligand_bonds = parse_conect_bonds(ligand_path, set(ligand_heavy["serial"].astype(int)))
    draw_3d_bonds(ax, ligand_heavy, ligand_bonds, color="#d97706", linewidth=cfg["overall_ligand_bond_width"], ligand=True)
    draw_3d_atoms(ax, ligand_heavy, ligand=True, size=cfg["overall_ligand_atom_size"])
    center = ligand_heavy[["x", "y", "z"]].mean()
    ax.scatter([center.x], [center.y], [center.z], color="#dc2626", s=100, edgecolors="white", linewidths=0.5, depthshade=False)
    set_axes_around(ax, ca[["x", "y", "z"]].values, margin=cfg["overall_margin"], zoom=cfg["overall_zoom"])
    ax.view_init(elev=22, azim=-46)
    clean_3d_axis(ax)
    ax.set_title(f"{best['drug']} + {best['gene']}\nBinding score = {best['binding_energy_kcal_mol']:.2f}", fontsize=9.5, weight="bold", pad=2)
    add_panel_label(ax, "C", x=-0.01, y=1.03, fontsize=15)


def draw_binding_site(ax, best: pd.Series, ligand_path: Path, protein_atoms: pd.DataFrame, ligand_atoms: pd.DataFrame) -> pd.DataFrame:
    cfg = FIGURE_CONFIG
    interactions = find_interactions(protein_atoms, ligand_atoms)
    ligand_heavy = ligand_atoms[ligand_atoms["element"] != "H"].copy()
    if interactions.empty:
        ligand_center = ligand_heavy[["x", "y", "z"]].mean().values
        protein_atoms["dist"] = np.linalg.norm(protein_atoms[["x", "y", "z"]].values - ligand_center, axis=1)
        site_atoms = protein_atoms.nsmallest(80, "dist")
    else:
        residues = set(interactions["residue"])
        labels = protein_atoms["resn"].astype(str) + protein_atoms["resi"].astype(str)
        ligand_center = ligand_heavy[["x", "y", "z"]].mean().values
        distances = np.linalg.norm(protein_atoms[["x", "y", "z"]].values - ligand_center, axis=1)
        protein_atoms = protein_atoms.copy()
        protein_atoms["dist_to_ligand_center"] = distances
        site_atoms = protein_atoms[labels.isin(residues) | (protein_atoms["dist_to_ligand_center"] <= 6.0)].copy()

    protein_bonds = infer_residue_bonds(site_atoms)
    ligand_bonds = parse_conect_bonds(ligand_path, set(ligand_heavy["serial"].astype(int)))
    draw_3d_bonds(ax, site_atoms, protein_bonds, color="#2b83ba", linewidth=cfg["binding_protein_bond_width"], alpha=0.78)
    draw_3d_atoms(ax, site_atoms, ligand=False, size=cfg["binding_protein_atom_size"], alpha=0.88)
    draw_3d_bonds(ax, ligand_heavy, ligand_bonds, color="#d97706", linewidth=cfg["binding_ligand_bond_width"], ligand=True)
    draw_3d_atoms(ax, ligand_heavy, ligand=True, size=cfg["binding_ligand_atom_size"])
    interaction_colors = {
        "hydrogen bond": "#2563eb",
        "hydrophobic contact": "#16a34a",
        "close contact": "#6b7280",
    }
    for _, row in interactions.head(10).iterrows():
        color = interaction_colors.get(row["interaction_type"], "#4b5563")
        ax.plot(
            [row.protein_x, row.ligand_x],
            [row.protein_y, row.ligand_y],
            [row.protein_z, row.ligand_z],
            color=color,
            linestyle=(0, (1, 2)),
            linewidth=1.35,
            alpha=0.85,
        )
    for _, row in interactions.head(4).iterrows():
        ax.text(row.protein_x, row.protein_y, row.protein_z, row.residue, fontsize=5.6, color="#111827", weight="bold")
    coords = pd.concat([site_atoms[["x", "y", "z"]], ligand_heavy[["x", "y", "z"]]], axis=0).values
    set_axes_around(ax, coords, margin=cfg["binding_margin"], zoom=cfg["binding_zoom"])
    ax.view_init(elev=23, azim=-62)
    clean_3d_axis(ax)
    ax.set_title("Binding-site zoom", fontsize=9.5, weight="bold", pad=2)
    add_panel_label(ax, "D", x=-0.02, y=1.03, fontsize=15)
    return interactions


def project_to_2d(coords: np.ndarray) -> np.ndarray:
    coords = np.asarray(coords, dtype=float)
    if coords.shape[0] < 2:
        return coords[:, :2]
    centered = coords - coords.mean(axis=0)
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    return centered @ vt[:2].T


def draw_plip_panel(ax, best: pd.Series, ligand_path: Path, ligand_atoms: pd.DataFrame, interactions: pd.DataFrame) -> None:
    cfg = FIGURE_CONFIG
    ax.set_title("PLIP interaction visualization", fontsize=9.5, weight="bold", pad=5)
    ax.axis("off")
    ligand_heavy = ligand_atoms[ligand_atoms["element"] != "H"].copy()
    coords3d = ligand_heavy[["x", "y", "z"]].values
    coords2d = project_to_2d(coords3d)
    if coords2d.size == 0:
        ax.text(0.5, 0.5, "No ligand pose available", ha="center", va="center")
        return
    scale = np.max(np.ptp(coords2d, axis=0))
    if scale == 0:
        scale = 1.0
    coords2d = coords2d / scale
    serial_to_xy = {int(serial): xy for serial, xy in zip(ligand_heavy["serial"], coords2d)}
    atom_to_xy: dict[str, np.ndarray] = {}
    for _, atom in ligand_heavy.iterrows():
        atom_to_xy.setdefault(str(atom.atom), serial_to_xy[int(atom.serial)])

    bonds = parse_conect_bonds(ligand_path, set(ligand_heavy["serial"].astype(int)))
    for a, b in bonds:
        if a in serial_to_xy and b in serial_to_xy:
            p, q = serial_to_xy[a], serial_to_xy[b]
            ax.plot([p[0], q[0]], [p[1], q[1]], color="#1f2937", linewidth=2.1, solid_capstyle="round", zorder=2)
    for _, atom in ligand_heavy.iterrows():
        x, y = serial_to_xy[int(atom.serial)]
        ax.scatter([x], [y], s=cfg["plip_atom_size"], facecolor=element_color(atom.element, ligand=True), edgecolor="white", linewidth=0.5, zorder=3)

    ax.text(0, -0.84, str(best["drug"]), ha="center", va="top", fontsize=8, weight="bold")
    if interactions.empty:
        ax.text(0, -1.1, "No close contacts detected", ha="center", fontsize=9)
        return

    shown = interactions.head(8).copy()
    colors = {
        "hydrogen bond": "#2563eb",
        "hydrophobic contact": "#16a34a",
        "close contact": "#6b7280",
    }
    angles = np.linspace(np.pi * 0.08, 2 * np.pi + np.pi * 0.08, len(shown), endpoint=False)
    for angle, (_, row) in zip(angles, shown.iterrows()):
        ligand_xy = atom_to_xy.get(str(row["ligand_atom"]), np.array([0.0, 0.0]))
        node = np.array([cfg["plip_node_radius_x"] * math.cos(angle), cfg["plip_node_radius_y"] * math.sin(angle)])
        color = colors.get(row["interaction_type"], "#666666")
        ax.plot([ligand_xy[0], node[0]], [ligand_xy[1], node[1]], color=color, linestyle=(0, (2, 2)), linewidth=1.15, alpha=0.78, zorder=1)
        ax.scatter([node[0]], [node[1]], s=cfg["plip_node_size"], facecolor="#eef2ff", edgecolor=color, linewidth=1.5, zorder=4)
        ax.text(
            node[0],
            node[1],
            f"{row['residue']}\n{row['distance_angstrom']:.1f} A",
            ha="center",
            va="center",
            fontsize=5.5,
            weight="bold",
            zorder=5,
        )
    x0, y0 = -1.38, -1.13
    for i, (name, color) in enumerate(colors.items()):
        y = y0 + 0.16 * i
        ax.plot([x0, x0 + 0.22], [y, y], color=color, linestyle=(0, (2, 2)), linewidth=1.8)
        ax.text(x0 + 0.27, y, name, va="center", fontsize=5.8)
    ax.set_xlim(*cfg["plip_xlim"])
    ax.set_ylim(*cfg["plip_ylim"])
    ax.set_aspect("equal", adjustable="box")
    for artist in [*ax.lines, *ax.collections, *ax.texts]:
        artist.set_clip_on(True)
        artist.set_clip_path(ax.patch)
    add_panel_label(ax, "E", x=-0.04, y=1.08, fontsize=15)


def draw_figure(results: pd.DataFrame, structure_meta: pd.DataFrame) -> pd.DataFrame:
    cfg = FIGURE_CONFIG
    best, _, ligand_path, protein_atoms, ligand_atoms = best_pair_context(results, structure_meta)
    fig = plt.figure(figsize=(cfg["fig_width"], cfg["fig_height"]), facecolor="white")
    gs = fig.add_gridspec(
        1,
        6,
        width_ratios=cfg["width_ratios"],
        wspace=cfg["subplots_adjust"]["wspace"],
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 2])
    ax_c = fig.add_subplot(gs[0, 3], projection="3d")
    ax_d = fig.add_subplot(gs[0, 4], projection="3d")
    ax_e = fig.add_subplot(gs[0, 5])
    draw_energy_panel(ax_a, results, max_pairs=int(cfg["energy_top_n"]))
    draw_docking_matrix(ax_b, results)
    draw_overall_structure(ax_c, best, ligand_path, protein_atoms, ligand_atoms)
    interactions = draw_binding_site(ax_d, best, ligand_path, protein_atoms, ligand_atoms)
    draw_plip_panel(ax_e, best, ligand_path, ligand_atoms, interactions)
    fig.subplots_adjust(**cfg["subplots_adjust"])
    output_basename = str(cfg["output_basename"])
    fig.savefig(FIG_DIR / f"{output_basename}.png", dpi=int(cfg["dpi"]), facecolor="white")
    fig.savefig(FIG_DIR / f"{output_basename}.pdf", facecolor="white")
    shutil.copy2(FIG_DIR / f"{output_basename}.png", FIG_DIR / "Block26_master_clean.png")
    shutil.copy2(FIG_DIR / f"{output_basename}.pdf", FIG_DIR / "Block26_master_clean.pdf")
    plt.close(fig)
    interactions.to_csv(DATA_DIR / "block26_best_pair_plip_style_interactions.tsv", sep="\t", index=False)
    draw_highres_panel_exports(results, structure_meta, interactions)
    return interactions


def draw_highres_panel_exports(results: pd.DataFrame, structure_meta: pd.DataFrame, interactions: pd.DataFrame) -> None:
    """Export every master panel as standalone high-resolution PNG/PDF files."""
    best, _, ligand_path, protein_atoms, ligand_atoms = best_pair_context(results, structure_meta)

    panel_specs = [
        ("Block26_panel_A_top3_binding_energy", (5.4, 6.4), "energy"),
        ("Block26_panel_B_docking_score_matrix", (7.2, 7.0), "matrix"),
        ("Block26_panel_C_top_complex_overall", (9.0, 7.2), "overall"),
        ("Block26_panel_D_binding_site_closeup", (8.2, 7.2), "site"),
        ("Block26_panel_E_plip_interaction_map", (7.0, 6.4), "plip"),
    ]
    for basename, figsize, kind in panel_specs:
        fig = plt.figure(figsize=figsize, facecolor="white")
        if kind == "energy":
            ax = fig.add_subplot(111)
            draw_energy_panel(ax, results, max_pairs=int(FIGURE_CONFIG["energy_top_n"]))
        elif kind == "matrix":
            ax = fig.add_subplot(111)
            draw_docking_matrix(ax, results)
        elif kind == "overall":
            ax = fig.add_subplot(111, projection="3d")
            draw_overall_structure(ax, best, ligand_path, protein_atoms, ligand_atoms)
        elif kind == "site":
            ax = fig.add_subplot(111, projection="3d")
            draw_binding_site(ax, best, ligand_path, protein_atoms, ligand_atoms)
        else:
            ax = fig.add_subplot(111)
            draw_plip_panel(ax, best, ligand_path, ligand_atoms, interactions)
        fig.tight_layout(pad=0.7)
        fig.savefig(FIG_DIR / f"{basename}.png", dpi=int(FIGURE_CONFIG["dpi"]), facecolor="white")
        fig.savefig(FIG_DIR / f"{basename}.pdf", facecolor="white")
        plt.close(fig)

    legacy_aliases = {
        "Block26_panel_A_top3_binding_energy": "Block26_panel_A_ranked_bars",
        "Block26_panel_B_docking_score_matrix": "Block26_panel_B_matrix_highres",
        "Block26_panel_C_top_complex_overall": "Block26_panel_C_overall_highres",
        "Block26_panel_D_binding_site_closeup": "Block26_panel_D_binding_site_highres",
    }
    for source, alias in legacy_aliases.items():
        for ext in ["png", "pdf"]:
            shutil.copy2(FIG_DIR / f"{source}.{ext}", FIG_DIR / f"{alias}.{ext}")


def cleanup_old_artifacts() -> None:
    for name in ["pdb", "pdb_v2", "ligands", "docking_results", "docking_results_v2"]:
        path = OUT_DIR / name
        if path.exists():
            shutil.rmtree(path)
    for name in ["block26_docking_results.tsv", "block26_docking_v2_results.tsv"]:
        path = DATA_DIR / name
        if path.exists():
            path.unlink()
    for path in OUT_DIR.rglob(".DS_Store"):
        path.unlink()


def write_summary(top3: pd.DataFrame, structure_meta: pd.DataFrame, ligand_meta: pd.DataFrame, results: pd.DataFrame) -> None:
    best = results.sort_values("binding_energy_kcal_mol").iloc[0]
    lines = [
        "method\tAutoDock Vina docking of Block25 candidate drugs against Block15 final prognostic genes",
        f"block25_top3_source\t{TOP3_TABLE}",
        f"block25_top10_source\t{TOP10_TABLE}",
        f"final_prognostic_gene_source\t{FINAL_FEATURES_TABLE}",
        "candidate_policy\tBlock25 had no Score > 0.7 key pairs; the figure uses the top three unique Block25 candidate drugs against the Block15 final prognostic genes, with all matrix cells generated by AutoDock Vina runs.",
        f"n_docking_pairs\t{len(results)}",
        f"software\tAutoDock Vina v1.2.7 ({VINA_BINARY})",
        "vina_seed\t20260511",
        f"ligand_source\tPubChem SDF",
        "protein_structure_policy\tRCSB PDB when available; PLOD1 used AlphaFold DB fallback because no RCSB experimental PDB entry was found for Q02809.",
        "vina_box_policy\tBlind docking box centered on the selected protein structure; box dimensions capped at 48 Angstrom for tractable Vina runs.",
        "ligand_preparation\tPubChem 3D SDF coordinates retained during Open Babel PDBQT conversion.",
        f"best_pair\t{best['drug']}|{best['gene']}",
        f"best_binding_energy_kcal_mol\t{best['binding_energy_kcal_mol']:.3f}",
        f"top3_results_table\t{DATA_DIR / 'block26_top3_docking_results.tsv'}",
        f"matrix_results_table\t{DATA_DIR / 'block26_drug_gene_matrix_docking_results.tsv'}",
        f"matrix_candidate_table\t{DATA_DIR / 'block26_matrix_candidate_pairs.tsv'}",
        f"structure_table\t{DATA_DIR / 'block26_protein_structure_sources.tsv'}",
        f"ligand_table\t{DATA_DIR / 'block26_ligand_sources.tsv'}",
        f"figure\t{FIG_DIR / 'Block26_master_figure.png'}",
        "individual_panels\tBlock26_panel_A_top3_binding_energy.png/.pdf,Block26_panel_B_docking_score_matrix.png/.pdf,Block26_panel_C_top_complex_overall.png/.pdf,Block26_panel_D_binding_site_closeup.png/.pdf,Block26_panel_E_plip_interaction_map.png/.pdf",
        f"pymol_scripts\t{PYMOL_DIR}",
    ]
    (OUT_DIR / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = f"""# Block26 molecular docking

This block performs molecular docking with AutoDock Vina, using the project
handling decided after Block25: Block25 displays the GraphBAN Top10 candidates,
and Block26 docks the top three unique Block25 candidate drugs against the
Block15 final prognostic genes to produce a complete drug-gene matrix.

## Inputs

- Block25 Top3 table: `{TOP3_TABLE}`
- Block25 Top10 table: `{TOP10_TABLE}`
- Block15 final prognostic genes: `{FINAL_FEATURES_TABLE}`
- Docked pairs: {len(results)}
- Candidate policy: no Block25 pair passed Score > 0.7; the top three unique
  Block25 candidate drugs are used for downstream exploratory docking.

## Protein and ligand structures

- VEGFA: RCSB PDB 1VPF, chain A extracted.
- LAMB1: RCSB PDB 8DMK, chain B extracted.
- RAC1: RCSB PDB 1MH1, chain A extracted.
- PLOD1: no RCSB experimental PDB entry was found for UniProt Q02809, so
  AlphaFold DB AF-Q02809-F1 was used as a transparent fallback.
- Ligands: PubChem SDF files for the Block25 candidate drugs.
- Vina box: blind docking box centered on the selected protein structure, with
  dimensions capped at 48 Angstrom for tractable Vina runs.
- Vina seed: 20260511.
- Ligand preparation: PubChem 3D SDF coordinates were retained during Open
  Babel PDBQT conversion.

## Results

- Best docking pair: {best['drug']} - {best['gene']}
- Best Vina binding energy: {best['binding_energy_kcal_mol']:.2f} kcal/mol

## Outputs

- Top3 pair docking results: `{DATA_DIR / 'block26_top3_docking_results.tsv'}`
- Drug-gene matrix docking results: `{DATA_DIR / 'block26_drug_gene_matrix_docking_results.tsv'}`
- Matrix candidate pairs: `{DATA_DIR / 'block26_matrix_candidate_pairs.tsv'}`
- Protein structure sources: `{DATA_DIR / 'block26_protein_structure_sources.tsv'}`
- Ligand sources: `{DATA_DIR / 'block26_ligand_sources.tsv'}`
- Figure: `{FIG_DIR / 'Block26_master_figure.png'}`
- Individual panels:
  `{FIG_DIR / 'Block26_panel_A_top3_binding_energy.png'}`
  `{FIG_DIR / 'Block26_panel_B_docking_score_matrix.png'}`
  `{FIG_DIR / 'Block26_panel_C_top_complex_overall.png'}`
  `{FIG_DIR / 'Block26_panel_D_binding_site_closeup.png'}`
  `{FIG_DIR / 'Block26_panel_E_plip_interaction_map.png'}`
- PyMOL scripts: `{PYMOL_DIR}`
"""
    (OUT_DIR / "README.md").write_text(readme, encoding="utf-8")


def copy_script_snapshot() -> None:
    source = Path(__file__).resolve()
    for destination in [CODE_DIR / "run_block26_top3_docking.py", CODE_DIR / "run_docking.py"]:
        destination = destination.resolve()
        if source == destination:
            continue
        shutil.copy2(source, destination)


def main() -> None:
    os.chdir(PROJECT_ROOT)
    mkdirs()
    if not TOP3_TABLE.exists():
        raise FileNotFoundError(f"Missing Block25 Top3 table: {TOP3_TABLE}")
    if not TOP10_TABLE.exists():
        raise FileNotFoundError(f"Missing Block25 Top10 table: {TOP10_TABLE}")
    if not Path(OBABEL).exists() and shutil.which("obabel") is None:
        raise FileNotFoundError("Open Babel (obabel) was not found on this Mac.")
    if not VINA_BINARY.exists() and shutil.which("vina") is None:
        raise FileNotFoundError(f"AutoDock Vina was not found: {VINA_BINARY}")

    top3 = pd.read_csv(TOP3_TABLE, sep="\t").head(3).copy()
    top3["rank_from_block25"] = range(1, len(top3) + 1)
    top10 = pd.read_csv(TOP10_TABLE, sep="\t").copy()
    matrix_pairs = build_matrix_candidate_pairs(top10)

    structure_rows = []
    receptor_pdbqt: dict[str, Path] = {}
    clean_pdbs: dict[str, Path] = {}
    boxes: dict[str, dict[str, float]] = {}
    for gene in sorted(matrix_pairs["gene"].unique()):
        meta = download_gene_structure(str(gene))
        structure_rows.append(meta)
        clean = Path(meta["clean_pdb"])
        clean_pdbs[str(gene)] = clean
        receptor_pdbqt[str(gene)] = prepare_receptor(str(gene), clean)
        boxes[str(gene)] = docking_box(clean)

    ligand_rows = []
    ligand_pdbqt: dict[str, Path] = {}
    for _, row in matrix_pairs.drop_duplicates("drug_base").iterrows():
        meta = download_ligand(str(row["drug_base"]), int(row["CID"]))
        ligand_rows.append(meta)
        ligand_pdbqt[str(row["drug_base"])] = prepare_ligand(str(row["drug_base"]), Path(meta["sdf"]))

    top3_results = []
    for _, pair in top3.iterrows():
        gene = str(pair["gene"])
        drug = str(pair["drug_base"])
        top3_results.append(run_vina(pair, receptor_pdbqt[gene], ligand_pdbqt[drug], boxes[gene]))

    matrix_results = []
    for _, pair in matrix_pairs.iterrows():
        gene = str(pair["gene"])
        drug = str(pair["drug_base"])
        matrix_results.append(run_vina(pair, receptor_pdbqt[gene], ligand_pdbqt[drug], boxes[gene]))

    structure_meta = pd.DataFrame(structure_rows)
    ligand_meta = pd.DataFrame(ligand_rows)
    result_df = pd.DataFrame(top3_results).sort_values("binding_energy_kcal_mol", ascending=True)
    matrix_result_df = pd.DataFrame(matrix_results).sort_values("binding_energy_kcal_mol", ascending=True)

    structure_meta.to_csv(DATA_DIR / "block26_protein_structure_sources.tsv", sep="\t", index=False)
    ligand_meta.to_csv(DATA_DIR / "block26_ligand_sources.tsv", sep="\t", index=False)
    top3.to_csv(DATA_DIR / "block26_block25_top3_input.tsv", sep="\t", index=False)
    matrix_pairs.to_csv(DATA_DIR / "block26_matrix_candidate_pairs.tsv", sep="\t", index=False)
    result_df.to_csv(DATA_DIR / "block26_top3_docking_results.tsv", sep="\t", index=False)
    matrix_result_df.to_csv(DATA_DIR / "block26_drug_gene_matrix_docking_results.tsv", sep="\t", index=False)

    write_pymol_scripts(matrix_result_df, structure_meta)
    draw_figure(matrix_result_df, structure_meta)
    write_summary(top3, structure_meta, ligand_meta, matrix_result_df)
    cleanup_old_artifacts()
    copy_script_snapshot()

    print("Done.")
    print(f"Docked pairs: {len(matrix_result_df)}")
    print(matrix_result_df[["drug", "gene", "GraphBAN_score", "binding_energy_kcal_mol"]].to_string(index=False))
    print(f"Figure: {FIG_DIR / 'Block26_master_figure.png'}")


if __name__ == "__main__":
    main()
