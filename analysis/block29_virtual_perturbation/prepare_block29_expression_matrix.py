#!/usr/bin/env python3
"""Prepare the Block29 scRNA count submatrix for scTenifoldKnk/Geneformer."""

from __future__ import annotations

import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd


def find_project_root() -> Path:
    for start in [Path(__file__).resolve(), Path.cwd().resolve()]:
        base = start if start.is_dir() else start.parent
        for path in [base, *base.parents]:
            if (path / "analysis").is_dir() and (path / "data").is_dir():
                return path
    raise FileNotFoundError("Could not locate project root.")


ROOT = find_project_root()
os.chdir(ROOT)
BD = ROOT / "results" / "block29_virtual_perturbation"
DATA_DIR = BD / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

PG = pd.read_csv(
    ROOT / "results" / "block15_101_machine_learning" / "data" / "block15_final_model_features.tsv",
    sep="\t",
)["gene_symbol"].astype(str).tolist()
COUNT_FILE = ROOT / "data" / "single_cell_gse149614" / "GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
STATE_FILE = ROOT / "results" / "block04_key_cell_state_partition" / "data" / "block04_key_cell_scores_with_states.tsv.gz"

N_HVG = 996
N_CELLS = 2000


def main() -> None:
    print("Preparing Block29 count submatrix")
    print(f"Final prognostic genes: {', '.join(PG)}")
    gene_variance: dict[str, float] = {}
    pg_expr: dict[str, np.ndarray] = {}
    with gzip.open(COUNT_FILE, "rt") as handle:
        cells = handle.readline().strip().split("\t")[1:]
        for line in handle:
            gene, values = line.rstrip("\n").split("\t", 1)
            vals = np.fromstring(values, sep="\t", dtype=np.float32)
            if gene in PG:
                pg_expr[gene] = vals
            else:
                gene_variance[gene] = float(np.var(np.log1p(vals)))
    missing = sorted(set(PG) - set(pg_expr))
    if missing:
        raise RuntimeError(f"Final genes missing from count matrix: {missing}")

    hvg = [gene for gene, _ in sorted(gene_variance.items(), key=lambda item: item[1], reverse=True)[:N_HVG]]
    selected_genes = list(dict.fromkeys(PG + hvg))

    key_ids = pd.read_csv(STATE_FILE, sep="\t", usecols=["Cell"])["Cell"].astype(str).tolist()
    key_ids = [cell for cell in key_ids if cell in set(cells)]
    rng = np.random.default_rng(20260511)
    n_key = min(650, len(key_ids))
    key_sub = rng.choice(key_ids, n_key, replace=False).tolist()
    remaining = [cell for cell in cells if cell not in set(key_sub)]
    random_sub = rng.choice(remaining, N_CELLS - n_key, replace=False).tolist()
    selected_cells = key_sub + random_sub
    cell_to_idx = {cell: i for i, cell in enumerate(cells)}
    idx = np.array([cell_to_idx[cell] for cell in selected_cells], dtype=int)

    rows = {}
    rows.update({gene: values[idx] for gene, values in pg_expr.items()})
    wanted = set(selected_genes) - set(rows)
    with gzip.open(COUNT_FILE, "rt") as handle:
        handle.readline()
        for line in handle:
            gene, values = line.rstrip("\n").split("\t", 1)
            if gene in wanted:
                rows[gene] = np.fromstring(values, sep="\t", dtype=np.float32)[idx]
                if len(rows) == len(selected_genes):
                    break

    matrix = pd.DataFrame.from_dict(rows, orient="index", columns=selected_cells).loc[selected_genes]
    matrix.to_csv(DATA_DIR / "block29_count_submatrix.tsv", sep="\t")
    pd.DataFrame({"cell_id": selected_cells, "source": ["key_cell"] * n_key + ["background"] * (N_CELLS - n_key)}).to_csv(
        DATA_DIR / "block29_count_submatrix_cells.tsv", sep="\t", index=False
    )
    print(f"Saved {matrix.shape[0]} genes x {matrix.shape[1]} cells")


if __name__ == "__main__":
    main()
