#!/usr/bin/env python3
"""Spatial autocorrelation of fibroblast-state signals across Visium sections.

The analysis uses un-smoothed cell2location spot estimates. Binary direct-
neighbour graphs are defined within each section using 1.2 times its median
nearest-neighbour distance, isolates are removed, and weights are row-
standardized. Positive spatial autocorrelation is tested with 9,999 spot-label
permutations. BH correction is applied separately to abundance and share.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree


STATES = ("LMS", "MMS", "HMS")
VARIABLES = ("abundance", "share")
N_PERMUTATIONS = 9_999
DEFAULT_SEED = 20261104


def project_root() -> Path:
    return Path(__file__).resolve().parents[1]


def bh_adjust(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted P values, preserving input order."""
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values)
    ranked = p_values[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def make_graph(coords: np.ndarray) -> tuple[csr_matrix, np.ndarray, float, int]:
    """Return row-standardized direct-neighbour weights and retained mask."""
    tree = cKDTree(coords)
    distances, _ = tree.query(coords, k=2)
    median_nearest = float(np.median(distances[:, 1]))
    threshold = 1.2 * median_nearest
    pairs = tree.query_pairs(threshold, output_type="ndarray")
    if pairs.size == 0:
        raise RuntimeError("No adjacent Visium spots were found.")

    rows = np.concatenate([pairs[:, 0], pairs[:, 1]])
    cols = np.concatenate([pairs[:, 1], pairs[:, 0]])
    adjacency = csr_matrix(
        (np.ones(len(rows), dtype=float), (rows, cols)),
        shape=(len(coords), len(coords)),
    )
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    retained = degree > 0
    n_isolated = int((~retained).sum())
    adjacency = adjacency[retained][:, retained].tocsr()
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    weights = adjacency.multiply((1.0 / degree)[:, None]).tocsr()
    return weights, retained, threshold, n_isolated


def morans_i_matrix(values: np.ndarray, weights: csr_matrix) -> np.ndarray:
    """Moran's I for columns of values with row-standardized weights."""
    centred = values - values.mean(axis=0, keepdims=True)
    denominator = np.sum(centred * centred, axis=0)
    if np.any(denominator <= 0):
        raise ValueError("Moran's I is undefined for a constant variable.")
    weighted = weights @ centred
    s0 = float(weights.sum())
    return (len(values) / s0) * np.sum(centred * weighted, axis=0) / denominator


def permutation_p_values(
    values: np.ndarray,
    weights: csr_matrix,
    observed: np.ndarray,
    rng: np.random.Generator,
    n_permutations: int,
    batch_size: int = 100,
) -> np.ndarray:
    """Upper-tail pseudo-P values for positive spatial autocorrelation."""
    centred = values - values.mean(axis=0, keepdims=True)
    denominator = np.sum(centred * centred, axis=0)
    s0 = float(weights.sum())
    multiplier = len(values) / s0
    exceedances = np.zeros(values.shape[1], dtype=np.int64)

    completed = 0
    while completed < n_permutations:
        batch = min(batch_size, n_permutations - completed)
        permutations = np.vstack([rng.permutation(len(values)) for _ in range(batch)])
        permuted = centred[permutations, :]
        flat = permuted.transpose(1, 0, 2).reshape(len(values), batch * values.shape[1])
        weighted = weights @ flat
        numerators = np.sum(flat * weighted, axis=0)
        permuted_i = (multiplier * numerators.reshape(batch, values.shape[1])) / denominator
        exceedances += np.sum(permuted_i >= observed[None, :], axis=0)
        completed += batch

    return (exceedances + 1.0) / (n_permutations + 1.0)


def run(input_path: Path, output_path: Path, seed: int, n_permutations: int) -> pd.DataFrame:
    frame = pd.read_csv(input_path, sep="\t")
    required = {
        "sample", "site_code", "spatial_x", "spatial_y",
        "Fibroblast_LMS", "Fibroblast_MMS", "Fibroblast_HMS",
    }
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    rows: list[dict[str, object]] = []
    for sample_index, (sample, section) in enumerate(frame.groupby("sample", sort=True)):
        coords = section[["spatial_x", "spatial_y"]].to_numpy(dtype=float)
        weights, retained, threshold, n_isolated = make_graph(coords)
        abundance = section[[f"Fibroblast_{state}" for state in STATES]].to_numpy(dtype=float)[retained]
        total = abundance.sum(axis=1, keepdims=True)
        if np.any(total <= 0):
            raise ValueError(f"Non-positive three-state abundance sum in {sample}.")
        share = abundance / total
        values = np.column_stack([abundance, share])
        observed = morans_i_matrix(values, weights)
        sample_seed = seed + sample_index
        rng = np.random.default_rng(sample_seed)
        perm_p = permutation_p_values(
            values, weights, observed, rng, n_permutations=n_permutations
        )

        for variable_index, variable in enumerate(VARIABLES):
            for state_index, state in enumerate(STATES):
                column_index = variable_index * len(STATES) + state_index
                rows.append({
                    "sample": sample,
                    "site_code": section["site_code"].iloc[0],
                    "state": state,
                    "variable": variable,
                    "n_spots": int(retained.sum()),
                    "n_isolated_excluded": n_isolated,
                    "morans_i": float(observed[column_index]),
                    "perm_p": float(perm_p[column_index]),
                    "bh_fdr": np.nan,
                    "seed": sample_seed,
                })
        print(
            f"{sample}: retained={retained.sum()}, isolated={n_isolated}, "
            f"neighbour_threshold={threshold:.3f}"
        )

    result = pd.DataFrame(rows)
    for variable in VARIABLES:
        mask = result["variable"].eq(variable)
        result.loc[mask, "bh_fdr"] = bh_adjust(result.loc[mask, "perm_p"].to_numpy())

    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, sep="\t", index=False, float_format="%.10g")
    return result


def print_summary(result: pd.DataFrame) -> None:
    summary = (
        result.groupby(["variable", "state"], sort=False)
        .agg(
            median_morans_i=("morans_i", "median"),
            min_morans_i=("morans_i", "min"),
            max_morans_i=("morans_i", "max"),
            n_fdr_lt_0_05=("bh_fdr", lambda x: int((x < 0.05).sum())),
        )
        .reset_index()
    )
    print("\nSummary across 12 sections")
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


def main() -> None:
    root = project_root()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=root / "results/block10_sc_spatial_joint_analysis/results/"
        "cell2location_current_block04_12sample_v1/"
        "block10_cell2location_12sample_spot_abundance.tsv",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=root / "results/block11_spatial_trajectory_analysis/data/"
        "block11_morans_i_by_section.tsv",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--permutations", type=int, default=N_PERMUTATIONS)
    args = parser.parse_args()

    result = run(args.input, args.output, args.seed, args.permutations)
    print_summary(result)
    print(f"\nWrote {args.output}")


if __name__ == "__main__":
    main()
