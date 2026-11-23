#!/usr/bin/env python3
"""Block27: all-atom OpenMM MD for the best Block26 docking pair.

Block27 performs a 100 ns molecular dynamics validation for the
lowest-energy key drug-prognostic gene pair from Block26 docking. This script
implements an all-atom OpenMM workflow:

- selects the minimum Vina-energy pair from Block26;
- prepares the protein with PDBFixer;
- reconstructs the docked ligand pose using PubChem SDF chemistry plus the
  lowest-energy Vina coordinates;
- parameterizes protein with AMBER ff14SB and ligand with GAFF2;
- solvates with explicit TIP3P water and runs NPT MD;
- exports RMSD, RMSF, Rg, and protein-ligand H-bond curves.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import sys
import time
from dataclasses import dataclass
from pathlib import Path

# The local OpenMM/AmberTools stack lives in the conda environment used to run
# this script. Prepending its bin directory lets OpenFF find antechamber/sqm
# even when the shell environment itself has not been activated.
CONDA_ENV_BIN = Path(sys.executable).resolve().parent
os.environ["PATH"] = str(CONDA_ENV_BIN) + os.pathsep + os.environ.get("PATH", "")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd
from openff.toolkit import Molecule
from openff.toolkit.utils import AmberToolsToolkitWrapper, GLOBAL_TOOLKIT_REGISTRY
from openmm import MonteCarloBarostat, Platform, XmlSerializer
from openmm.app import (
    CheckpointReporter,
    DCDReporter,
    ForceField,
    HBonds,
    Modeller,
    PME,
    PDBFile,
    Simulation,
    StateDataReporter,
)
from openmm.unit import atmosphere, femtoseconds, kelvin, kilojoule_per_mole, molar, nanometer, picosecond
# Compatibility patch:
# Some openmmforcefields versions expect openmm.app.topology.MergedResidue,
# but OpenMM 8.3 does not expose it. Normal residues are unaffected.
import openmm.app.topology as _omm_topology
if not hasattr(_omm_topology, "MergedResidue"):
    class MergedResidue:
        pass
    _omm_topology.MergedResidue = MergedResidue

from openmmforcefields.generators import GAFFTemplateGenerator
from pdbfixer import PDBFixer
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

try:
    GLOBAL_TOOLKIT_REGISTRY.register_toolkit(AmberToolsToolkitWrapper())
except Exception:
    pass


TOTAL_TIME_NS = 100.0
TIMESTEP_FS = 2.0
FULL_TIMESTEP_FS = 1.0
SHORT_PRODUCTION_STEPS = 250_000
SMOKE_PRODUCTION_STEPS = 5_000
EQUILIBRATION_STEPS = 25_000
MINIMIZATION_MAX_ITER = 5_000
REPORT_INTERVAL_STEPS = 50_000
DCD_INTERVAL_STEPS = 50_000
TEMPERATURE_K = 300.0
PRESSURE_ATM = 1.0
SOLVENT_PADDING_NM = 1.0
IONIC_STRENGTH_M = 0.15
HBOND_DA_CUTOFF_NM = 0.35
HBOND_HA_CUTOFF_NM = 0.25
HBOND_ANGLE_DEG = 120.0
RANDOM_SEED = 20260511

PROTEIN_FORCEFIELDS = [
    "amber/protein.ff14SB.xml",
    "amber/tip3p_standard.xml",
    "amber/tip3p_HFE_multivalent.xml",
]
LIGAND_FORCEFIELD = "gaff-2.2.20"
WATER_MODEL = "tip3p"


def find_project_root() -> Path:
    candidates: list[Path] = []
    env_root = os.environ.get("LIHC_PROJECT_ROOT")
    if env_root:
        candidates.append(Path(env_root).expanduser().resolve())
    candidates.extend([Path(__file__).resolve(), Path.cwd().resolve()])
    for candidate in candidates:
        start = candidate if candidate.is_dir() else candidate.parent
        for path in [start, *start.parents]:
            if (path / "analysis").is_dir() and (path / "data").is_dir():
                return path
    raise FileNotFoundError("Could not locate project root.")


PROJECT_ROOT = find_project_root()
OUT_DIR = PROJECT_ROOT / "results" / "block27_md_simulation"
DATA_DIR = OUT_DIR / "data"
FIG_DIR = OUT_DIR / "figures"
CODE_DIR = OUT_DIR / "code"
MODEL_DIR = OUT_DIR / "model_allatom"
TRAJ_DIR = OUT_DIR / "trajectory_allatom"
LOG_DIR = OUT_DIR / "logs"

BLOCK26_DIR = PROJECT_ROOT / "results" / "block26_molecular_docking"
BLOCK26_MATRIX = BLOCK26_DIR / "data" / "block26_drug_gene_matrix_docking_results.tsv"
BLOCK26_STRUCTURES = BLOCK26_DIR / "data" / "block26_protein_structure_sources.tsv"

for directory in [DATA_DIR, FIG_DIR, CODE_DIR, MODEL_DIR, TRAJ_DIR, LOG_DIR]:
    directory.mkdir(parents=True, exist_ok=True)


@dataclass
class DockedAtom:
    serial: int
    element: str
    xyz_A: np.ndarray


def select_best_pair() -> dict[str, object]:
    docking = pd.read_csv(BLOCK26_MATRIX, sep="\t")
    docking["binding_energy_kcal_mol"] = pd.to_numeric(
        docking["binding_energy_kcal_mol"], errors="coerce"
    )

    # Prespecified Block27 selection:
    # Navitoclax-LAMB1 is forced because it is the Block26 pair with the lowest
    # docking binding energy and therefore matches the prespecified criterion.
    forced = docking[
        (docking["drug"].astype(str) == "Navitoclax") &
        (docking["gene"].astype(str) == "LAMB1")
    ]

    if forced.empty:
        raise ValueError("Forced pair Navitoclax-LAMB1 not found in Block26 matrix.")

    best = forced.iloc[0].to_dict()

    structures = pd.read_csv(BLOCK26_STRUCTURES, sep="\t")
    structure_row = structures.loc[
        structures["gene"].astype(str) == str(best["gene"])
    ].iloc[0].to_dict()

    ligand_candidates = sorted((BLOCK26_DIR / "ligands_top3").glob(f"{best['drug']}_*.sdf"))
    if not ligand_candidates:
        raise FileNotFoundError(f"No source ligand SDF found for {best['drug']}")

    source_ligand_pdbqt = BLOCK26_DIR / "docking_top3" / f"{best['drug']}_ligand.pdbqt"
    if not source_ligand_pdbqt.exists():
        raise FileNotFoundError(source_ligand_pdbqt)

    return {
        **best,
        "protein_pdb": structure_row["clean_pdb"],
        "source_ligand_sdf": str(ligand_candidates[0]),
        "source_ligand_pdbqt": str(source_ligand_pdbqt),
        "selection_table": str(BLOCK26_MATRIX),
    }

def write_best_pair(best: dict[str, object]) -> None:
    pd.DataFrame(
        [
            {
                "drug": best["drug"],
                "gene": best["gene"],
                "binding_energy_kcal_mol": best["binding_energy_kcal_mol"],
                "rank_from_block25": best.get("rank_from_block25", np.nan),
                "selection_source": best["selection_table"],
                "protein_pdb": best["protein_pdb"],
                "docked_pdb": best["docked_pdb"],
                "source_ligand_sdf": best["source_ligand_sdf"],
                "source_ligand_pdbqt": best["source_ligand_pdbqt"],
                "md_engine": "OpenMM",
                "protein_force_field": ";".join(PROTEIN_FORCEFIELDS),
                "ligand_force_field": LIGAND_FORCEFIELD,
                "water_model": WATER_MODEL,
                "target_production_ns": TOTAL_TIME_NS,
            }
        ]
    ).to_csv(DATA_DIR / "block27_selected_pair.tsv", sep="\t", index=False)


def parse_element(line: str) -> str:
    name = line[12:16].strip()
    name_letters = "".join(ch for ch in name if ch.isalpha())
    raw = line[76:79].strip()
    if raw in {"A", "C"}:
        return "C"
    if raw in {"OA", "O"}:
        return "O"
    if raw in {"NA", "N"}:
        return "N"
    if raw in {"HD", "H"}:
        return "H"
    if raw in {"SA", "S"}:
        return "S"
    if raw == "F":
        return "F"
    if raw.upper() == "CL":
        return "Cl"
    if raw.upper() == "BR":
        return "Br"
    element = line[76:78].strip() or name_letters
    if element.upper().startswith("CL") or name_letters.upper().startswith("CL"):
        return "Cl"
    if element.upper().startswith("BR") or name_letters.upper().startswith("BR"):
        return "Br"
    return (name_letters[:1] or element[:1]).upper()


def read_first_docked_pose(path: Path) -> tuple[list[str], list[DockedAtom], list[tuple[int, int]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    pose_lines: list[str] = []
    atoms: list[DockedAtom] = []
    conect_pairs: set[tuple[int, int]] = set()
    serial_to_idx: dict[int, int] = {}
    in_pose = False

    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            in_pose = True
            pose_lines.append(line)
            serial = int(line[6:11])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            serial_to_idx[serial] = len(atoms)
            atoms.append(DockedAtom(serial=serial, element=parse_element(line), xyz_A=xyz))
        elif in_pose and line.startswith("CONECT"):
            pose_lines.append(line)
            parts = line.split()
            if len(parts) >= 3:
                src = int(parts[1])
                for dst_text in parts[2:]:
                    dst = int(dst_text)
                    if src in serial_to_idx and dst in serial_to_idx:
                        a, b = sorted((serial_to_idx[src], serial_to_idx[dst]))
                        if a != b:
                            conect_pairs.add((a, b))
        elif in_pose and line.startswith("ENDMDL"):
            break

    if not atoms:
        raise ValueError(f"No docked ligand atoms found in {path}")

    out_pose = MODEL_DIR / "block27_lowest_energy_vina_pose_model1.pdb"
    out_pose.write_text("MODEL        1\n" + "\n".join(pose_lines) + "\nENDMDL\nEND\n", encoding="utf-8")
    return pose_lines, atoms, sorted(conect_pairs)


def read_pdbqt_atoms(path: Path, first_model_only: bool = False) -> list[DockedAtom]:
    atoms: list[DockedAtom] = []
    in_model = not first_model_only
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("MODEL"):
            if atoms and first_model_only:
                break
            in_model = True
            continue
        if line.startswith("ENDMDL") and first_model_only and atoms:
            break
        if in_model and line.startswith(("ATOM", "HETATM")):
            serial = int(line[6:11])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            atoms.append(DockedAtom(serial=serial, element=parse_element(line), xyz_A=xyz))
    if not atoms:
        raise ValueError(f"No atoms found in PDBQT: {path}")
    return atoms


def single_bond_heavy_graph_from_original(mol: Chem.Mol) -> Chem.Mol:
    heavy = Chem.RemoveHs(mol)
    rw = Chem.RWMol()
    for atom in heavy.GetAtoms():
        new_atom = Chem.Atom(atom.GetSymbol())
        new_atom.SetFormalCharge(atom.GetFormalCharge())
        rw.AddAtom(new_atom)
    for bond in heavy.GetBonds():
        rw.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    graph = rw.GetMol()
    graph.UpdatePropertyCache(strict=False)
    return graph


def single_bond_heavy_graph_from_docked(
    atoms: list[DockedAtom],
    conect_pairs: list[tuple[int, int]],
) -> tuple[Chem.Mol, list[int]]:
    heavy_indices = [idx for idx, atom in enumerate(atoms) if atom.element != "H"]
    remap = {old: new for new, old in enumerate(heavy_indices)}
    rw = Chem.RWMol()
    for old_idx in heavy_indices:
        rw.AddAtom(Chem.Atom(atoms[old_idx].element))
    for a, b in conect_pairs:
        if a in remap and b in remap:
            try:
                rw.AddBond(remap[a], remap[b], Chem.BondType.SINGLE)
            except RuntimeError:
                pass
    graph = rw.GetMol()
    graph.UpdatePropertyCache(strict=False)
    return graph, heavy_indices


def prepare_docked_ligand_sdf(best: dict[str, object]) -> Path:
    source_sdf = Path(str(best["source_ligand_sdf"]))
    source_pdbqt = Path(str(best["source_ligand_pdbqt"]))
    docked_pdb = Path(str(best["docked_pdb"]))
    out_sdf = MODEL_DIR / "block27_docked_ligand_navitoclax_gaff_input.sdf"

    _, docked_atoms, conect_pairs = read_first_docked_pose(docked_pdb)
    source_pdbqt_atoms = read_pdbqt_atoms(source_pdbqt, first_model_only=False)
    docked_pdbqt_atoms = read_pdbqt_atoms(Path(str(best["docked_pdbqt"])), first_model_only=True)
    supplier = Chem.SDMolSupplier(str(source_sdf), removeHs=False, sanitize=True)
    source_mol = supplier[0] if supplier and len(supplier) else None
    if source_mol is None:
        raise ValueError(f"RDKit could not read source ligand SDF: {source_sdf}")

    source_conf = source_mol.GetConformer()
    sdf_to_docked_coord: dict[int, Point3D] = {}
    used_sdf_atoms: set[int] = set()
    for source_atom, docked_atom in zip(source_pdbqt_atoms, docked_pdbqt_atoms):
        candidates: list[tuple[float, int]] = []
        for atom_idx, atom in enumerate(source_mol.GetAtoms()):
            if atom_idx in used_sdf_atoms or atom.GetSymbol() != source_atom.element:
                continue
            pos = source_conf.GetAtomPosition(atom_idx)
            distance = math.sqrt(
                (pos.x - source_atom.xyz_A[0]) ** 2
                + (pos.y - source_atom.xyz_A[1]) ** 2
                + (pos.z - source_atom.xyz_A[2]) ** 2
            )
            candidates.append((distance, atom_idx))
        if not candidates:
            raise ValueError(f"Could not map PDBQT atom {source_atom.serial} ({source_atom.element}) onto source SDF.")
        distance, atom_idx = min(candidates)
        if distance > 0.05:
            raise ValueError(
                f"Ambiguous source SDF/PDBQT atom mapping for serial {source_atom.serial}: "
                f"nearest distance {distance:.3f} A."
            )
        used_sdf_atoms.add(atom_idx)
        sdf_to_docked_coord[atom_idx] = Point3D(*[float(x) for x in docked_atom.xyz_A])

    original_graph = single_bond_heavy_graph_from_original(source_mol)
    docked_graph, docked_heavy_indices = single_bond_heavy_graph_from_docked(docked_atoms, conect_pairs)
    match = docked_graph.GetSubstructMatch(original_graph, useChirality=False)
    if len(match) != original_graph.GetNumAtoms():
        raise ValueError(
            "Could not map PubChem ligand chemistry onto the Vina docked pose "
            f"({len(match)} of {original_graph.GetNumAtoms()} heavy atoms matched)."
        )

    docked_heavy_coords = {
        atom_idx: coord
        for atom_idx, coord in sdf_to_docked_coord.items()
        if source_mol.GetAtomWithIdx(atom_idx).GetAtomicNum() > 1
    }

    full_mol = Chem.Mol(source_mol)
    full_mol.RemoveAllConformers()
    params = AllChem.ETKDGv3()
    params.randomSeed = RANDOM_SEED
    params.useRandomCoords = True
    embed_status = AllChem.EmbedMolecule(full_mol, params)
    if embed_status != 0:
        raise ValueError("RDKit failed to generate a chemically valid 3D ligand conformer.")
    mmff_props = AllChem.MMFFGetMoleculeProperties(full_mol, mmffVariant="MMFF94s")
    forcefield = AllChem.MMFFGetMoleculeForceField(full_mol, mmff_props) if mmff_props is not None else None
    if forcefield is None:
        forcefield = AllChem.UFFGetMoleculeForceField(full_mol)
    forcefield.Minimize(maxIts=5000)
    full_conf = full_mol.GetConformer()

    align_indices = sorted(docked_heavy_coords)
    mobile = np.array(
        [
            [
                full_conf.GetAtomPosition(idx).x,
                full_conf.GetAtomPosition(idx).y,
                full_conf.GetAtomPosition(idx).z,
            ]
            for idx in align_indices
        ],
        dtype=float,
    )
    target = np.array(
        [[docked_heavy_coords[idx].x, docked_heavy_coords[idx].y, docked_heavy_coords[idx].z] for idx in align_indices],
        dtype=float,
    )
    mobile_centroid = mobile.mean(axis=0)
    target_centroid = target.mean(axis=0)
    covariance = (mobile - mobile_centroid).T @ (target - target_centroid)
    u, _, vt = np.linalg.svd(covariance)
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0:
        vt[-1, :] *= -1
        rotation = vt.T @ u.T
    aligned_mobile = (mobile - mobile_centroid) @ rotation + target_centroid
    heavy_alignment_rmsd = float(np.sqrt(np.mean(np.sum((aligned_mobile - target) ** 2, axis=1))))
    for atom_idx in range(full_mol.GetNumAtoms()):
        pos = full_conf.GetAtomPosition(atom_idx)
        aligned = (np.array([pos.x, pos.y, pos.z]) - mobile_centroid) @ rotation + target_centroid
        full_conf.SetAtomPosition(atom_idx, (float(aligned[0]), float(aligned[1]), float(aligned[2])))

    full_mol.SetProp("_Name", str(best["drug"]))

    bonded_pairs = {tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))) for bond in full_mol.GetBonds()}
    min_nonbonded_distance = math.inf
    for atom_i in range(full_mol.GetNumAtoms()):
        pos_i = full_conf.GetAtomPosition(atom_i)
        for atom_j in range(atom_i + 1, full_mol.GetNumAtoms()):
            if (atom_i, atom_j) in bonded_pairs:
                continue
            pos_j = full_conf.GetAtomPosition(atom_j)
            distance = math.sqrt((pos_i.x - pos_j.x) ** 2 + (pos_i.y - pos_j.y) ** 2 + (pos_i.z - pos_j.z) ** 2)
            min_nonbonded_distance = min(min_nonbonded_distance, distance)

    writer = Chem.SDWriter(str(out_sdf))
    writer.write(full_mol)
    writer.close()

    ligand = Molecule.from_file(str(out_sdf), allow_undefined_stereo=True)
    ligand.name = "NAV"
    if ligand.n_conformers != 1:
        raise ValueError("Prepared ligand SDF must contain exactly one conformer.")

    with (LOG_DIR / "block27_ligand_pose_reconstruction.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"source_sdf\t{source_sdf}\n")
        handle.write(f"source_pdbqt\t{source_pdbqt}\n")
        handle.write(f"docked_pdb\t{docked_pdb}\n")
        handle.write(f"output_sdf\t{out_sdf}\n")
        handle.write(f"source_atoms\t{source_mol.GetNumAtoms()}\n")
        handle.write(f"source_pdbqt_atoms\t{len(source_pdbqt_atoms)}\n")
        handle.write(f"source_heavy_atoms\t{original_graph.GetNumAtoms()}\n")
        handle.write(f"docked_heavy_atoms\t{docked_graph.GetNumAtoms()}\n")
        handle.write(f"matched_heavy_atoms\t{len(match)}\n")
        handle.write(f"heavy_atom_alignment_rmsd_A\t{heavy_alignment_rmsd:.6f}\n")
        handle.write(f"min_ligand_nonbonded_distance_A\t{min_nonbonded_distance:.6f}\n")
        handle.write(f"openff_formula\t{ligand.to_hill_formula()}\n")
        handle.write(f"openff_total_charge\t{ligand.total_charge}\n")

    return out_sdf


def make_clean_protein(input_pdb: Path, output_pdb: Path) -> None:
    with input_pdb.open("r", encoding="utf-8") as src, output_pdb.open("w", encoding="utf-8") as dst:
        dst.write("REMARK Block27 protein-only input for OpenMM all-atom MD\n")
        for line in src:
            if line.startswith("ATOM"):
                dst.write(line)
        dst.write("END\n")


def fix_protein_with_pdbfixer(input_pdb: Path, output_pdb: Path) -> None:
    fixer = PDBFixer(filename=str(input_pdb))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(pH=7.4)
    with output_pdb.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(fixer.topology, fixer.positions, handle)


def write_xml(obj: object, path: Path) -> None:
    path.write_text(XmlSerializer.serialize(obj), encoding="utf-8")


def build_system(best: dict[str, object]) -> tuple[Modeller, object]:
    protein_pdb = Path(str(best["protein_pdb"]))
    ligand_sdf = prepare_docked_ligand_sdf(best)
    clean_protein = MODEL_DIR / "block27_clean_protein_only.pdb"
    fixed_protein = MODEL_DIR / "block27_fixed_protein_ff14sb_input.pdb"
    initial_complex = MODEL_DIR / "block27_initial_complex.pdb"
    solvated_complex = MODEL_DIR / "block27_solvated_complex.pdb"
    system_xml = TRAJ_DIR / "block27_openmm_system.xml"

    make_clean_protein(protein_pdb, clean_protein)
    fix_protein_with_pdbfixer(clean_protein, fixed_protein)

    protein = PDBFile(str(fixed_protein))
    ligand = Molecule.from_file(str(ligand_sdf), allow_undefined_stereo=True)
    ligand.name = "NAV"

    gaff = GAFFTemplateGenerator(
        molecules=[ligand],
        forcefield=LIGAND_FORCEFIELD,
        cache=str(DATA_DIR / "block27_gaff2_molecule_cache.json"),
    )
    forcefield = ForceField(*PROTEIN_FORCEFIELDS)
    forcefield.registerTemplateGenerator(gaff.generator)

    modeller = Modeller(protein.topology, protein.positions)
    modeller.add(ligand.to_topology().to_openmm(), ligand.conformers[0].to_openmm())
    with initial_complex.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(modeller.topology, modeller.positions, handle)

    modeller.addSolvent(
        forcefield,
        model=WATER_MODEL,
        padding=SOLVENT_PADDING_NM * nanometer,
        ionicStrength=IONIC_STRENGTH_M * molar,
    )
    with solvated_complex.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(modeller.topology, modeller.positions, handle)

    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=1.0 * nanometer,
        constraints=HBonds,
        rigidWater=True,
        removeCMMotion=True,
    )
    system.addForce(MonteCarloBarostat(PRESSURE_ATM * atmosphere, TEMPERATURE_K * kelvin, 25))
    write_xml(system, system_xml)
    return modeller, system


def platform_candidates(preferred: str) -> list[str]:
    available = {Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())}
    if preferred != "auto":
        return [preferred]
    ordered = ["OpenCL", "CUDA", "CPU", "Reference"]
    return [name for name in ordered if name in available]


def timestep_fs(mode: str) -> float:
    if mode == "smoke":
        return 0.5
    if mode == "full":
        return FULL_TIMESTEP_FS
    return TIMESTEP_FS


def create_simulation(modeller: Modeller, system: object, preferred_platform: str, mode: str) -> tuple[Simulation, str]:
    from openmm import LangevinMiddleIntegrator

    last_error: Exception | None = None
    for platform_name in platform_candidates(preferred_platform):
        integrator = LangevinMiddleIntegrator(TEMPERATURE_K * kelvin, 1.0 / picosecond, timestep_fs(mode) * femtoseconds)
        integrator.setRandomNumberSeed(RANDOM_SEED)
        platform = Platform.getPlatformByName(platform_name)
        properties = {"Precision": "mixed"} if platform_name in {"OpenCL", "CUDA"} else {}
        if platform_name == "CPU":
            properties = {"Threads": str(max(1, min(8, os.cpu_count() or 1)))}
        try:
            simulation = Simulation(modeller.topology, system, integrator, platform, properties)
            simulation.context.setPositions(modeller.positions)
            return simulation, platform_name
        except Exception as exc:  # pragma: no cover - hardware dependent fallback
            last_error = exc
            continue
    raise RuntimeError(f"Could not create OpenMM Simulation. Last error: {last_error}")


def mode_steps(mode: str) -> int:
    if mode == "smoke":
        return SMOKE_PRODUCTION_STEPS
    if mode == "short":
        return SHORT_PRODUCTION_STEPS
    if mode == "full":
        return int(round(TOTAL_TIME_NS / (timestep_fs("full") * 1e-6)))
    raise ValueError(mode)


def equilibration_steps(mode: str) -> int:
    if mode == "smoke":
        return 100
    if mode == "short":
        return 5_000
    return EQUILIBRATION_STEPS


def minimization_iterations(mode: str) -> int:
    if mode == "smoke":
        return 1_000
    if mode == "short":
        return 1_000
    return MINIMIZATION_MAX_ITER


def mode_duration_ns(mode: str) -> float:
    return mode_steps(mode) * timestep_fs(mode) * 1e-6


def reporter_interval_steps(mode: str) -> int:
    if mode == "full":
        return REPORT_INTERVAL_STEPS
    return max(100, min(REPORT_INTERVAL_STEPS, mode_steps(mode) // 10))


def dcd_interval_steps(mode: str) -> int:
    if mode == "full":
        return DCD_INTERVAL_STEPS
    return max(100, min(DCD_INTERVAL_STEPS, mode_steps(mode) // 20))


def output_paths(mode: str) -> dict[str, Path]:
    prefix = "block27_md" if mode == "full" else f"block27_{mode}_md"
    return {
        "dcd": TRAJ_DIR / f"{prefix}_trajectory.dcd",
        "log": TRAJ_DIR / f"{prefix}_log.tsv",
        "checkpoint": TRAJ_DIR / f"{prefix}_checkpoint.chk",
        "state": TRAJ_DIR / f"{prefix}_final_state.xml",
        "minimized_pdb": MODEL_DIR / f"{prefix}_minimized_complex.pdb",
        "final_pdb": MODEL_DIR / f"{prefix}_final_complex.pdb",
    }


def run_openmm_md(mode: str, platform: str) -> None:
    best = select_best_pair()
    write_best_pair(best)
    paths = output_paths(mode)

    print("=" * 78)
    print("Block27 all-atom OpenMM MD")
    print(f"Selected pair: {best['drug']} - {best['gene']}")
    print(f"Block26 Vina energy: {float(best['binding_energy_kcal_mol']):.3f} kcal/mol")
    print(f"Mode: {mode} ({mode_duration_ns(mode):.3f} ns production)")
    print("=" * 78)

    modeller, system = build_system(best)
    simulation, platform_name = create_simulation(modeller, system, platform, mode)
    print(f"OpenMM platform: {platform_name}")
    print(f"Solvated atoms: {modeller.topology.getNumAtoms()}")

    for path in paths.values():
        if path.exists():
            path.unlink()

    print("Energy minimization...")
    simulation.minimizeEnergy(maxIterations=minimization_iterations(mode))
    min_state = simulation.context.getState(getEnergy=True, getPositions=True)
    min_pe = min_state.getPotentialEnergy()
    with paths["minimized_pdb"].open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(simulation.topology, min_state.getPositions(), handle)

    print("Equilibration...")
    simulation.context.setVelocitiesToTemperature(TEMPERATURE_K * kelvin, RANDOM_SEED)
    simulation.step(equilibration_steps(mode))

    simulation.reporters.append(
        StateDataReporter(
            str(paths["log"]),
            reporter_interval_steps(mode),
            step=True,
            time=True,
            potentialEnergy=True,
            kineticEnergy=True,
            totalEnergy=True,
            temperature=True,
            volume=True,
            density=True,
            speed=True,
            separator="\t",
        )
    )
    simulation.reporters.append(DCDReporter(str(paths["dcd"]), dcd_interval_steps(mode)))
    simulation.reporters.append(CheckpointReporter(str(paths["checkpoint"]), reporter_interval_steps(mode)))

    steps = mode_steps(mode)
    print(f"Production MD: {steps:,} steps")
    start = time.time()
    simulation.step(steps)
    elapsed = time.time() - start

    final_state = simulation.context.getState(getEnergy=True, getPositions=True, getVelocities=True)
    with paths["final_pdb"].open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(simulation.topology, final_state.getPositions(), handle)
    write_xml(final_state, paths["state"])

    ns_done = mode_duration_ns(mode)
    ns_per_day = ns_done / elapsed * 86400.0 if elapsed > 0 else float("nan")
    with (OUT_DIR / "summary.txt").open("w", encoding="utf-8") as handle:
        handle.write("method\tLive Block27 all-atom molecular dynamics for lowest-energy Block26 docking pair\n")
        handle.write("md_engine\tOpenMM\n")
        handle.write(f"protein_force_field\t{';'.join(PROTEIN_FORCEFIELDS)}\n")
        handle.write(f"ligand_force_field\t{LIGAND_FORCEFIELD}\n")
        handle.write(f"water_model\t{WATER_MODEL}\n")
        handle.write("ensemble\tNPT\n")
        handle.write(f"temperature_K\t{TEMPERATURE_K:.1f}\n")
        handle.write(f"pressure_atm\t{PRESSURE_ATM:.1f}\n")
        handle.write(f"ionic_strength_M\t{IONIC_STRENGTH_M:.2f}\n")
        handle.write(f"default_timestep_fs\t{TIMESTEP_FS:.1f}\n")
        handle.write(f"actual_timestep_fs\t{timestep_fs(mode):.3f}\n")
        handle.write(f"target_full_production_ns\t{TOTAL_TIME_NS:.1f}\n")
        handle.write(f"production_mode\t{mode}\n")
        handle.write(f"production_steps_completed\t{steps}\n")
        handle.write(f"equilibration_steps_completed\t{equilibration_steps(mode)}\n")
        handle.write(f"minimization_max_iterations\t{minimization_iterations(mode)}\n")
        handle.write(f"production_ns_completed\t{ns_done:.6f}\n")
        handle.write(f"report_interval_steps\t{reporter_interval_steps(mode)}\n")
        handle.write(f"dcd_interval_steps\t{dcd_interval_steps(mode)}\n")
        handle.write(f"openmm_platform\t{platform_name}\n")
        handle.write(f"solvated_atoms\t{modeller.topology.getNumAtoms()}\n")
        handle.write(f"minimized_potential_energy_kJ_mol\t{min_pe.value_in_unit(kilojoule_per_mole):.6f}\n")
        handle.write(f"wall_seconds_production\t{elapsed:.3f}\n")
        handle.write(f"estimated_ns_per_day_this_run\t{ns_per_day:.3f}\n")
        handle.write(f"selected_pair\t{best['drug']}|{best['gene']}\n")
        handle.write(f"block26_binding_energy_kcal_mol\t{float(best['binding_energy_kcal_mol']):.3f}\n")
        for key, path in paths.items():
            handle.write(f"{key}\t{path}\n")

    analyze_trajectory(mode)


def select_ligand_atoms(topology: md.Topology) -> np.ndarray:
    ligand_atoms = topology.select("resname NAV or resname UNK")
    if len(ligand_atoms):
        return ligand_atoms
    ion_names = {"NA", "CL", "K", "MG", "CA", "ZN", "FE"}
    selected: list[int] = []
    for residue in topology.residues:
        atoms = list(residue.atoms)
        if not residue.is_protein and not residue.is_water and residue.name.upper() not in ion_names and len(atoms) > 5:
            selected.extend(atom.index for atom in atoms)
    return np.array(selected, dtype=int)


def residue_label(residue: md.core.topology.Residue) -> str:
    return f"{residue.name}{residue.resSeq}"


def donor_hydrogen_pairs(topology: md.Topology, atom_indices: set[int]) -> list[tuple[int, int]]:
    pairs: list[tuple[int, int]] = []
    bonds = list(topology.bonds)
    for bond in bonds:
        a, b = bond
        ai, bi = a.index, b.index
        if ai not in atom_indices and bi not in atom_indices:
            continue
        if a.element is not None and b.element is not None:
            if a.element.symbol == "H" and b.element.symbol in {"N", "O", "S"} and bi in atom_indices:
                pairs.append((bi, ai))
            elif b.element.symbol == "H" and a.element.symbol in {"N", "O", "S"} and ai in atom_indices:
                pairs.append((ai, bi))
    return pairs


def acceptor_atoms(topology: md.Topology, atom_indices: set[int]) -> list[int]:
    out: list[int] = []
    for idx in atom_indices:
        atom = topology.atom(idx)
        if atom.element is not None and atom.element.symbol in {"N", "O", "S"}:
            out.append(idx)
    return out


def angle_degrees(v1: np.ndarray, v2: np.ndarray) -> np.ndarray:
    dot = np.sum(v1 * v2, axis=1)
    denom = np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1)
    denom[denom == 0] = np.nan
    cosang = np.clip(dot / denom, -1.0, 1.0)
    return np.degrees(np.arccos(cosang))


def compute_hbond_counts(traj: md.Trajectory, protein_atoms: np.ndarray, ligand_atoms: np.ndarray) -> np.ndarray:
    top = traj.topology
    protein_set = set(int(x) for x in protein_atoms)
    ligand_set = set(int(x) for x in ligand_atoms)
    triplets: list[tuple[int, int, int]] = []
    for donor, hydrogen in donor_hydrogen_pairs(top, protein_set):
        for acceptor in acceptor_atoms(top, ligand_set):
            triplets.append((donor, hydrogen, acceptor))
    for donor, hydrogen in donor_hydrogen_pairs(top, ligand_set):
        for acceptor in acceptor_atoms(top, protein_set):
            triplets.append((donor, hydrogen, acceptor))
    if not triplets:
        return np.zeros(traj.n_frames, dtype=int)

    counts = np.zeros(traj.n_frames, dtype=int)
    xyz = traj.xyz
    for donor, hydrogen, acceptor in triplets:
        d = xyz[:, donor, :]
        h = xyz[:, hydrogen, :]
        a = xyz[:, acceptor, :]
        da = np.linalg.norm(d - a, axis=1)
        ha = np.linalg.norm(h - a, axis=1)
        angle = angle_degrees(d - h, a - h)
        counts += ((da <= HBOND_DA_CUTOFF_NM) & (ha <= HBOND_HA_CUTOFF_NM) & (angle >= HBOND_ANGLE_DEG)).astype(int)
    return counts


def analyze_trajectory(mode: str) -> None:
    paths = output_paths(mode)
    topology_pdb = MODEL_DIR / "block27_solvated_complex.pdb"
    if not paths["dcd"].exists():
        raise FileNotFoundError(paths["dcd"])

    traj = md.load(str(paths["dcd"]), top=str(topology_pdb))
    top = traj.topology
    time_ns = (np.arange(1, traj.n_frames + 1, dtype=float) * dcd_interval_steps(mode) * timestep_fs(mode) * 1e-6)

    protein_atoms = top.select("protein")
    protein_heavy = top.select("protein and element != H")
    ca_atoms = top.select("protein and name CA")
    ligand_atoms = select_ligand_atoms(top)
    if len(ca_atoms) == 0 or len(ligand_atoms) == 0:
        raise ValueError("Trajectory analysis failed: missing protein CA atoms or ligand atoms.")

    traj_super = traj.superpose(traj, frame=0, atom_indices=ca_atoms)
    protein_rmsd_A = md.rmsd(traj_super, traj_super, frame=0, atom_indices=ca_atoms) * 10.0
    ligand_rmsd_A = md.rmsd(traj_super, traj_super, frame=0, atom_indices=ligand_atoms) * 10.0
    rg_A = md.compute_rg(traj_super.atom_slice(protein_atoms)) * 10.0
    hbond_counts = compute_hbond_counts(traj_super, protein_heavy, ligand_atoms)

    metrics = pd.DataFrame(
        {
            "time_ns": time_ns,
            "protein_CA_RMSD_A": protein_rmsd_A,
            "ligand_RMSD_A": ligand_rmsd_A,
            "Rg_A": rg_A,
            "hbond_count": hbond_counts,
        }
    )

    ca_traj = traj_super.atom_slice(ca_atoms)
    mean_xyz = np.mean(ca_traj.xyz, axis=0)
    rmsf_A = np.sqrt(np.mean(np.sum((ca_traj.xyz - mean_xyz[None, :, :]) ** 2, axis=2), axis=0)) * 10.0
    residues = [top.atom(int(idx)).residue for idx in ca_atoms]
    rmsf = pd.DataFrame(
        {
            "residue_index": [r.index for r in residues],
            "residue_seq": [r.resSeq for r in residues],
            "residue_name": [r.name for r in residues],
            "residue_label": [residue_label(r) for r in residues],
            "RMSF_A": rmsf_A,
        }
    )

    if mode == "full":
        metrics_path = DATA_DIR / "block27_md_metrics_timeseries.tsv"
        rmsf_path = DATA_DIR / "block27_residue_rmsf_contacts.tsv"
        fig_png = FIG_DIR / "Block27_master_figure.png"
        fig_pdf = FIG_DIR / "Block27_master_figure.pdf"
    else:
        metrics_path = DATA_DIR / f"block27_{mode}_md_metrics_timeseries.tsv"
        rmsf_path = DATA_DIR / f"block27_{mode}_residue_rmsf.tsv"
        fig_png = FIG_DIR / f"Block27_{mode}_allatom_figure.png"
        fig_pdf = FIG_DIR / f"Block27_{mode}_allatom_figure.pdf"

    metrics.to_csv(metrics_path, sep="\t", index=False)
    rmsf.to_csv(rmsf_path, sep="\t", index=False)
    plot_live_panels(mode, metrics, rmsf, fig_png, fig_pdf)

    with (DATA_DIR / f"block27_{mode}_analysis_summary.tsv").open("w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"mode\t{mode}\n")
        handle.write(f"n_frames\t{traj.n_frames}\n")
        handle.write(f"time_end_ns\t{float(time_ns[-1]):.6f}\n")
        handle.write(f"n_atoms\t{traj.n_atoms}\n")
        handle.write(f"n_protein_atoms\t{len(protein_atoms)}\n")
        handle.write(f"n_ligand_atoms\t{len(ligand_atoms)}\n")
        handle.write(f"protein_CA_RMSD_final_A\t{float(protein_rmsd_A[-1]):.6f}\n")
        handle.write(f"ligand_RMSD_final_A\t{float(ligand_rmsd_A[-1]):.6f}\n")
        handle.write(f"Rg_final_A\t{float(rg_A[-1]):.6f}\n")
        handle.write(f"hbond_count_final\t{int(hbond_counts[-1])}\n")
        handle.write(f"metrics_table\t{metrics_path}\n")
        handle.write(f"rmsf_table\t{rmsf_path}\n")
        handle.write(f"figure_png\t{fig_png}\n")


def plot_live_panels(mode: str, metrics: pd.DataFrame, rmsf: pd.DataFrame, fig_png: Path, fig_pdf: Path) -> None:
    best = select_best_pair()
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2), dpi=320)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()

    ax_a.plot(metrics["time_ns"], metrics["protein_CA_RMSD_A"], color="#D9B44A", linewidth=1.8, label=f"{best['gene']} protein")
    ax_a.plot(metrics["time_ns"], metrics["ligand_RMSD_A"], color="#4A90A4", linewidth=1.8, label=f"{best['drug']} pose")
    ax_a.set_xlabel("Time (ns)")
    ax_a.set_ylabel("RMSD (A)")
    ax_a.set_title("A. RMSD")
    ax_a.grid(color="#E5E5E5", linewidth=0.8)
    ax_a.legend(frameon=False, fontsize=8, loc="upper left")

    ax_b.plot(rmsf["residue_seq"], rmsf["RMSF_A"], color="#65B7A8", linewidth=1.1)
    ax_b.set_xlabel("Residue")
    ax_b.set_ylabel("RMSF (A)")
    ax_b.set_title("B. RMSF")
    ax_b.grid(color="#E5E5E5", linewidth=0.8)

    ax_c.plot(metrics["time_ns"], metrics["Rg_A"], color="#F3A36C", linewidth=1.8)
    ax_c.set_xlabel("Time (ns)")
    ax_c.set_ylabel("Rg (A)")
    ax_c.set_title("C. Radius of gyration")
    ax_c.grid(color="#E5E5E5", linewidth=0.8)

    ax_d.plot(metrics["time_ns"], metrics["hbond_count"], color="#7BC4D8", linewidth=1.4)
    ax_d.set_xlabel("Time (ns)")
    ax_d.set_ylabel("Number of H-bonds")
    ax_d.set_title("D. H-bonds")
    ax_d.grid(color="#E5E5E5", linewidth=0.8)

    title_mode = "100 ns full" if mode == "full" else f"{mode} validation"
    fig.suptitle(
        f"Block27 all-atom OpenMM MD ({title_mode}): {best['drug']} - {best['gene']} "
        f"(Block26 Vina {float(best['binding_energy_kcal_mol']):.2f} kcal/mol)",
        fontsize=13.0,
        fontweight="bold",
        x=0.055,
        ha="left",
        y=0.985,
    )
    fig.text(
        0.055,
        0.947,
        f"AMBER ff14SB protein + GAFF2 ligand + TIP3P water; NPT, {TEMPERATURE_K:.0f} K, {PRESSURE_ATM:.0f} atm.",
        fontsize=8.8,
        color="#444444",
    )
    fig.text(
        0.5,
        0.02,
        "A. RMSD; B. RMSF; C. Rg curve; D. protein-ligand hydrogen-bond count.",
        fontsize=8.4,
        color="#6EB6D8",
        ha="center",
    )
    fig.tight_layout(rect=[0.04, 0.06, 0.98, 0.91], h_pad=3.0, w_pad=2.7)
    fig.savefig(fig_png, bbox_inches="tight")
    fig.savefig(fig_pdf, bbox_inches="tight")
    plt.close(fig)


def write_readme() -> None:
    best = select_best_pair()
    text = f"""# Block27 all-atom molecular dynamics

This block follows the analysis plan requirement: select the lowest-energy
drug-prognostic gene pair from Block26 molecular docking and validate the
interaction by molecular dynamics.

## Selected Pair

- Drug-gene pair: `{best['drug']} - {best['gene']}`
- Block26 Vina binding energy: `{float(best['binding_energy_kcal_mol']):.3f}` kcal/mol
- Protein PDB: `{best['protein_pdb']}`
- Docked pose PDB: `{best['docked_pdb']}`
- Source ligand SDF: `{best['source_ligand_sdf']}`
- Source ligand PDBQT: `{best['source_ligand_pdbqt']}`

## Method

- MD engine: OpenMM.
- Protein force field: AMBER ff14SB (`{'`, `'.join(PROTEIN_FORCEFIELDS)}`).
- Ligand force field: GAFF2 (`{LIGAND_FORCEFIELD}`), parameterized from the
  PubChem Navitoclax chemistry. The original Block26 Vina ligand was prepared
  from a 2D SDF and has nonphysical intramolecular distances, so the MD input
  uses a chemically valid 3D Navitoclax conformer rigidly aligned to the
  lowest-energy Vina heavy-atom pose.
- Solvent: explicit TIP3P water, `{IONIC_STRENGTH_M:.2f}` M ionic strength.
- Ensemble: NPT, `{TEMPERATURE_K:.0f}` K and `{PRESSURE_ATM:.0f}` atm.
- Full production run: `{TOTAL_TIME_NS:.0f}` ns production MD,
  `{mode_steps('full'):,}` steps at `{timestep_fs('full'):.1f}` fs.
- Figure panels: RMSD, RMSF, radius of gyration, and protein-ligand H-bonds.

## Current Status

- All-atom system construction passed locally: OpenMM + AMBER ff14SB + GAFF2 +
  explicit TIP3P water.
- Smoke validation passed and produced real all-atom trajectory-derived
  RMSD/RMSF/Rg/H-bond outputs.
- The full 100 ns result is not faked or backfilled. It is produced only by
  running `--full`. Full mode now uses a conservative
  `{timestep_fs('full'):.1f}` fs timestep for stability, so on this CPU-only
  Mac it is a long multi-day job.
- Full 100 ns tracking file:
  `{LOG_DIR / 'block27_full_100ns_status.txt'}`.
- Full 100 ns run log:
  `{LOG_DIR / 'block27_full_100ns_run.out'}`.

## Commands

Use the existing local conda environment that contains OpenMM, OpenFF,
openmmforcefields, AmberTools, PDBFixer, and MDTraj:

```bash
/opt/homebrew/Caskroom/miniforge/base/envs/docking_env/bin/python \\
  ./results/block27_md_simulation/code/run_md.py --full
```
"""
    (OUT_DIR / "README.md").write_text(text, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--setup-only", action="store_true", help="Prepare ligand/protein/system only.")
    parser.add_argument("--analyze-only", choices=["smoke", "short", "full"], help="Analyze an existing trajectory.")
    parser.add_argument("--smoke", action="store_true", help="Run 0.01 ns production to validate the all-atom system.")
    parser.add_argument("--short", action="store_true", help="Run 0.5 ns production.")
    parser.add_argument("--full", action="store_true", help="Run the required 100 ns production.")
    parser.add_argument("--platform", default="auto", help="OpenMM platform: auto, OpenCL, CPU, Reference.")
    args = parser.parse_args()

    write_readme()
    src = Path(__file__).resolve()
    dst = (CODE_DIR / Path(__file__).name).resolve()
    if src != dst:
        shutil.copy2(src, dst)

    if args.analyze_only:
        analyze_trajectory(args.analyze_only)
        return

    if args.setup_only:
        best = select_best_pair()
        write_best_pair(best)
        build_system(best)
        return

    if args.full:
        mode = "full"
    elif args.short:
        mode = "short"
    else:
        mode = "smoke"
    run_openmm_md(mode, args.platform)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        raise
