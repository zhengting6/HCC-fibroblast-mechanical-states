#!/usr/bin/env python3
"""Block25 GraphBAN virtual screening.

Analysis plan method:
1. Use prognostic genes from Block15.
2. Use differential chemotherapy drugs from Block24.
3. Input drug SMILES and protein sequences into GraphBAN.
4. Keep drug-gene pairs with Score > 0.7.
5. Draw the key drug-prognostic gene network.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import quote

import matplotlib

matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import networkx as nx
import pandas as pd
import requests

try:
    from rdkit import Chem
    from rdkit.Chem import Draw
except Exception:  # pragma: no cover
    Chem = None
    Draw = None


UNIPROT_IDS = {
    "VEGFA": "P15692",
    "LAMB1": "P07942",
    "RAC1": "P63000",
    "PLOD1": "Q02809",
    "ITGA2": "P17301",
}


def find_project_root(start: Path) -> Path:
    current = start.resolve()
    for parent in [current, *current.parents]:
        if (parent / "analysis").is_dir() and (parent / "data").is_dir():
            return parent
    raise RuntimeError(f"Could not locate project root from {start}")


PROJECT_ROOT = find_project_root(Path(__file__).resolve())
OUT_DIR = PROJECT_ROOT / "results" / "block25_drug_gene_network"
DATA_DIR = OUT_DIR / "data"
FIG_DIR = OUT_DIR / "figures"
CODE_DIR = OUT_DIR / "code"

BLOCK15_FINAL_GENES = (
    PROJECT_ROOT
    / "results"
    / "block15_101_machine_learning"
    / "data"
    / "block15_final_model_features.tsv"
)
BLOCK24_DIFF_DRUGS = (
    PROJECT_ROOT
    / "results"
    / "block24_drug_sensitivity_analysis"
    / "data"
    / "block24_differential_drugs_p_lt_0.05.tsv"
)
GDSC_ANNOT = PROJECT_ROOT / "data" / "drug_sensitivity" / "osf" / "screened_compunds_rel_8.2.csv"
GRAPHBAN_DIR = PROJECT_ROOT / "GraphBAN" / "case_study"
GRAPHBAN_MODEL_ROOT = PROJECT_ROOT / "GraphBAN" / "Ablation_study" / "ablation_bindingdb"
GRAPHBAN_ENV_PYTHON = Path(os.environ.get("GRAPHBAN_PYTHON", PROJECT_ROOT / "graphban_env" / "bin" / "python"))


def mkdirs() -> None:
    for path in [DATA_DIR, FIG_DIR, CODE_DIR]:
        path.mkdir(parents=True, exist_ok=True)
    for path in FIG_DIR.glob("*"):
        if path.is_file():
            path.unlink()


def base_drug_name(drug: str) -> str:
    return re.sub(r"_[0-9]+$", "", str(drug)).strip()


def drug_id_from_name(drug: str) -> int | None:
    m = re.search(r"_([0-9]+)$", str(drug))
    return int(m.group(1)) if m else None


def norm_key(x: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(x).lower())


def read_block_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    if not BLOCK15_FINAL_GENES.exists():
        raise FileNotFoundError(f"Missing Block15 final genes: {BLOCK15_FINAL_GENES}")
    if not BLOCK24_DIFF_DRUGS.exists():
        raise FileNotFoundError(f"Missing Block24 differential drugs: {BLOCK24_DIFF_DRUGS}")
    if not GDSC_ANNOT.exists():
        raise FileNotFoundError(f"Missing local GDSC annotation: {GDSC_ANNOT}")

    genes = pd.read_csv(BLOCK15_FINAL_GENES, sep="\t")
    genes = genes.rename(columns={genes.columns[0]: "gene"})
    genes["gene"] = genes["gene"].astype(str).str.strip()
    genes = genes[genes["gene"] != ""].drop_duplicates("gene")

    drugs = pd.read_csv(BLOCK24_DIFF_DRUGS, sep="\t")
    drugs = drugs.copy()
    drugs["drug_base"] = drugs["drug"].map(base_drug_name)
    drugs["drug_id"] = drugs["drug"].map(drug_id_from_name)

    annot = pd.read_csv(GDSC_ANNOT)
    annot = annot.rename(columns={"DRUG_ID": "drug_id"})
    annot["drug_id"] = pd.to_numeric(annot["drug_id"], errors="coerce").astype("Int64")
    annot["DRUG_NAME"] = annot["DRUG_NAME"].astype(str).str.strip()
    annot["SYNONYMS"] = annot["SYNONYMS"].fillna("").astype(str)
    annot["TARGET"] = annot["TARGET"].fillna("").astype(str).str.strip()
    annot["TARGET_PATHWAY"] = annot["TARGET_PATHWAY"].fillna("").astype(str).str.strip()

    drugs = drugs.merge(
        annot[["drug_id", "DRUG_NAME", "SYNONYMS", "TARGET", "TARGET_PATHWAY"]],
        on="drug_id",
        how="left",
    )
    drugs["gdsc_drug_name"] = drugs["DRUG_NAME"].where(
        drugs["DRUG_NAME"].notna() & (drugs["DRUG_NAME"].astype(str) != "nan"),
        drugs["drug_base"],
    )
    return genes, drugs, annot


def load_existing_smiles() -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for path in [
        DATA_DIR / "block25_drug_smiles_checked.tsv",
        DATA_DIR / "block25_drug_smiles.tsv",
    ]:
        if not path.exists():
            continue
        try:
            df = pd.read_csv(path, sep="\t", dtype=str)
        except Exception:
            continue
        cols = set(df.columns)
        if not {"drug", "SMILES"}.issubset(cols):
            continue
        for _, row in df.iterrows():
            drug = str(row.get("drug", "")).strip()
            smiles = str(row.get("SMILES", "")).strip()
            if not drug or not smiles:
                continue
            out[norm_key(drug)] = {
                "cid": str(row.get("CID", "")).strip(),
                "smiles": smiles,
                "title": drug,
                "query_term": "local_previous_block25",
                "source": str(path),
            }
    return out


def read_pubchem_cache(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    cache = {}
    for _, row in df.iterrows():
        cache[str(row["term"])] = row.to_dict()
    return cache


def write_pubchem_cache(path: Path, cache: dict[str, dict[str, str]]) -> None:
    if not cache:
        return
    df = pd.DataFrame(cache.values())
    df = df.sort_values(["success", "term"], ascending=[False, True])
    df.to_csv(path, sep="\t", index=False)


def pubchem_property_for_name(term: str, cache: dict[str, dict[str, str]]) -> dict[str, str]:
    term = str(term).strip()
    if term in cache:
        return cache[term]
    if not term or term.lower() in {"nan", "none"}:
        rec = {"term": term, "success": "False", "cid": "", "title": "", "smiles": "", "error": "empty"}
        cache[term] = rec
        return rec

    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        + quote(term, safe="")
        + "/property/CanonicalSMILES,IsomericSMILES,Title/JSON"
    )
    try:
        r = requests.get(url, timeout=12)
        if r.status_code == 200:
            props = r.json()["PropertyTable"]["Properties"][0]
            smiles = (
                props.get("IsomericSMILES")
                or props.get("CanonicalSMILES")
                or props.get("SMILES")
                or props.get("ConnectivitySMILES")
                or ""
            )
            rec = {
                "term": term,
                "success": "True",
                "cid": str(props.get("CID", "")),
                "title": str(props.get("Title", "")),
                "smiles": str(smiles),
                "error": "",
            }
        else:
            rec = {
                "term": term,
                "success": "False",
                "cid": "",
                "title": "",
                "smiles": "",
                "error": f"HTTP {r.status_code}",
            }
    except Exception as exc:
        rec = {"term": term, "success": "False", "cid": "", "title": "", "smiles": "", "error": repr(exc)}
    cache[term] = rec
    time.sleep(0.12)
    return rec


def candidate_pubchem_terms(row: pd.Series) -> list[str]:
    raw = [
        row.get("gdsc_drug_name", ""),
        row.get("drug_base", ""),
        str(row.get("drug_base", "")).replace(".", "-"),
        str(row.get("drug_base", "")).replace(".", " "),
        str(row.get("drug_base", "")).replace("-", " "),
    ]
    syn = str(row.get("SYNONYMS", ""))
    if syn and syn.lower() != "nan":
        raw.extend([s.strip() for s in re.split(r"[,;]", syn) if s.strip()])

    seen = set()
    out = []
    for term in raw:
        term = str(term).strip()
        if not term or term.lower() in {"nan", "none"}:
            continue
        if term not in seen:
            out.append(term)
            seen.add(term)
    return out


def valid_smiles(smiles: str) -> bool:
    if not smiles or smiles.lower() == "nan":
        return False
    if Chem is None:
        return True
    return Chem.MolFromSmiles(smiles) is not None


def build_drug_smiles(drugs: pd.DataFrame, refresh: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    cache_path = DATA_DIR / "block25_pubchem_query_cache.tsv"
    pubchem_cache = {} if refresh else read_pubchem_cache(cache_path)
    local_smiles = load_existing_smiles()

    records = []
    missing = []

    total_drugs = len(drugs)
    for i, (_, row) in enumerate(drugs.iterrows(), start=1):
        candidates = candidate_pubchem_terms(row)
        result = None

        for term in candidates:
            local = local_smiles.get(norm_key(term))
            if local and valid_smiles(local["smiles"]):
                result = {
                    "CID": local["cid"],
                    "SMILES": local["smiles"],
                    "pubchem_title": local["title"],
                    "smiles_query": local["query_term"],
                    "smiles_source": local["source"],
                }
                break

        if result is None:
            for term in candidates:
                rec = pubchem_property_for_name(term, pubchem_cache)
                if rec.get("success") == "True" and valid_smiles(rec.get("smiles", "")):
                    result = {
                        "CID": rec.get("cid", ""),
                        "SMILES": rec.get("smiles", ""),
                        "pubchem_title": rec.get("title", ""),
                        "smiles_query": term,
                        "smiles_source": "PubChem PUG REST",
                    }
                    break

        base = {
            "drug": row["drug"],
            "drug_base": row["drug_base"],
            "drug_id": row["drug_id"],
            "gdsc_drug_name": row.get("gdsc_drug_name", row["drug_base"]),
            "sensitivity_group": row["sensitivity_group"],
            "delta_median_ic50": row["delta_median"],
            "p_value_block24": row["p_value"],
            "FDR_block24": row["FDR"],
            "GDSC_target": row.get("TARGET", ""),
            "GDSC_target_pathway": row.get("TARGET_PATHWAY", ""),
        }

        if result is None:
            missing.append({**base, "searched_terms": "; ".join(candidates)})
        else:
            records.append({**base, **result})

        if i == 1 or i % 10 == 0 or i == total_drugs:
            write_pubchem_cache(cache_path, pubchem_cache)
            print(
                f"SMILES {i}/{total_drugs}: valid={len(records)} missing={len(missing)}",
                flush=True,
            )

    write_pubchem_cache(cache_path, pubchem_cache)

    smiles_df = pd.DataFrame(records)
    missing_df = pd.DataFrame(missing)
    smiles_df.to_csv(DATA_DIR / "block25_drug_smiles.tsv", sep="\t", index=False)
    missing_df.to_csv(DATA_DIR / "block25_drug_smiles_missing.tsv", sep="\t", index=False)
    return smiles_df, missing_df


def fetch_uniprot_sequence(gene: str, cache: dict[str, dict[str, str]]) -> dict[str, str]:
    if gene in cache:
        return cache[gene]

    uid = UNIPROT_IDS.get(gene)
    urls = []
    if uid:
        urls.append((uid, f"https://rest.uniprot.org/uniprotkb/{uid}.json"))
    urls.append(
        (
            "",
            "https://rest.uniprot.org/uniprotkb/search?"
            + "query="
            + quote(f"(gene_exact:{gene}) AND (organism_id:9606)", safe="():")
            + "&fields=accession,gene_names,sequence&format=json&size=1",
        )
    )

    for preferred_uid, url in urls:
        try:
            r = requests.get(url, timeout=12)
            if r.status_code != 200:
                continue
            js = r.json()
            item = js if "sequence" in js else (js.get("results") or [None])[0]
            if not item:
                continue
            sequence = item["sequence"]["value"]
            rec = {
                "gene": gene,
                "uniprot_id": preferred_uid or item.get("primaryAccession", ""),
                "sequence": sequence,
                "length": str(len(sequence)),
                "source": "UniProt REST",
            }
            cache[gene] = rec
            time.sleep(0.12)
            return rec
        except Exception:
            continue
    raise RuntimeError(f"Could not retrieve UniProt protein sequence for {gene}")


def build_protein_sequences(genes: pd.DataFrame) -> pd.DataFrame:
    cache_path = DATA_DIR / "block25_uniprot_sequence_cache.tsv"
    cache = {}
    if cache_path.exists():
        old = pd.read_csv(cache_path, sep="\t", dtype=str).fillna("")
        for _, row in old.iterrows():
            if row.get("gene") and row.get("sequence"):
                cache[row["gene"]] = row.to_dict()

    records = [fetch_uniprot_sequence(gene, cache) for gene in genes["gene"].tolist()]
    protein_df = pd.DataFrame(records)
    protein_df["length"] = pd.to_numeric(protein_df["length"], errors="coerce").astype(int)
    protein_df.to_csv(cache_path, sep="\t", index=False)
    protein_df.to_csv(DATA_DIR / "block25_protein_sequences.tsv", sep="\t", index=False)
    return protein_df


def build_graphban_input(smiles_df: pd.DataFrame, protein_df: pd.DataFrame) -> tuple[Path, Path]:
    rows = []
    meta = []
    row_id = 0
    for _, d in smiles_df.iterrows():
        for _, p in protein_df.iterrows():
            row_id += 1
            rows.append({"SMILES": d["SMILES"], "Protein": p["sequence"], "Y": 0})
            meta.append(
                {
                    "row_id": row_id,
                    "drug": d["drug"],
                    "drug_base": d["drug_base"],
                    "drug_id": d["drug_id"],
                    "gdsc_drug_name": d["gdsc_drug_name"],
                    "gene": p["gene"],
                    "uniprot_id": p["uniprot_id"],
                    "CID": d["CID"],
                    "SMILES": d["SMILES"],
                    "protein_length": p["length"],
                    "sensitivity_group": d["sensitivity_group"],
                    "delta_median_ic50": d["delta_median_ic50"],
                    "p_value_block24": d["p_value_block24"],
                    "FDR_block24": d["FDR_block24"],
                    "GDSC_target": d["GDSC_target"],
                    "GDSC_target_pathway": d["GDSC_target_pathway"],
                    "smiles_query": d["smiles_query"],
                    "smiles_source": d["smiles_source"],
                }
            )
    input_path = DATA_DIR / "block25_graphban_input.csv"
    meta_path = DATA_DIR / "block25_graphban_pair_meta.tsv"
    pd.DataFrame(rows).to_csv(input_path, index=False)
    pd.DataFrame(meta).to_csv(meta_path, sep="\t", index=False)
    return input_path, meta_path


def patch_graphban_predict() -> Path:
    source = GRAPHBAN_DIR / "predict.py"
    patched = CODE_DIR / "graphban_predict_block25_compat.py"
    text = source.read_text(encoding="utf-8")
    text = text.replace("return pth_files_sorted[30:50]", "return pth_files_sorted")
    text = text.replace(
        "modelG.load_state_dict(torch.load(model))",
        "modelG.load_state_dict(torch.load(model, map_location=device, weights_only=False))",
    )
    text = text.replace(
        "new_data['predicted_value'] = df_test['row_average']\nprint(new_data.head())",
        "new_data['predicted_value'] = df_test['row_average']\n"
        "for col in [c for c in df_test.columns if c.startswith('pred')]:\n"
        "    new_data[col] = df_test[col]\n"
        "print(new_data.head())",
    )
    patched.write_text(text, encoding="utf-8")
    return patched


def prepare_graphban_models() -> Path:
    model_dir = DATA_DIR / "graphban_bindingdb_5model_ensemble"
    model_dir.mkdir(parents=True, exist_ok=True)
    for old in model_dir.glob("*.pth"):
        old.unlink()

    seeds = [12, 14, 16, 18, 20]
    for i, seed in enumerate(seeds, start=31):
        src_dir = GRAPHBAN_MODEL_ROOT / f"result_f_bindingdb{seed}"
        candidates = sorted(src_dir.glob("best_model_epoch_*.pth"))
        if not candidates:
            raise FileNotFoundError(f"Missing BindingDB GraphBAN checkpoint in {src_dir}")
        shutil.copy2(candidates[-1], model_dir / f"model_epoch_{i}.pth")
    return model_dir


def run_graphban(input_path: Path, force: bool = False) -> Path:
    raw_pred = DATA_DIR / "block25_graphban_bindingdb_predictions.csv"
    if raw_pred.exists() and not force:
        try:
            n_pred = pd.read_csv(raw_pred, usecols=[0]).shape[0]
            n_input = pd.read_csv(input_path, usecols=[0]).shape[0]
            if n_pred == n_input:
                return raw_pred
            raw_pred.unlink()
        except Exception:
            raw_pred.unlink(missing_ok=True)

    if not GRAPHBAN_ENV_PYTHON.exists():
        raise FileNotFoundError(
            f"GraphBAN Python environment not found: {GRAPHBAN_ENV_PYTHON}. "
            "Install GraphBAN dependencies or set the path in run_block25_graphban.py."
        )
    if not GRAPHBAN_DIR.exists():
        raise FileNotFoundError(f"GraphBAN case_study directory not found: {GRAPHBAN_DIR}")

    patched = patch_graphban_predict()
    model_dir = prepare_graphban_models()
    save_name = "block25_graphban_bindingdb_predictions.csv"
    command = [
        str(GRAPHBAN_ENV_PYTHON),
        str(patched),
        "--test_path",
        str(input_path),
        "--folder_path",
        str(model_dir),
        "--save_dir",
        save_name,
    ]
    env = os.environ.copy()
    env["PYTHONPATH"] = str(GRAPHBAN_DIR) + os.pathsep + env.get("PYTHONPATH", "")
    env.setdefault("HF_HUB_OFFLINE", "1")
    env.setdefault("TRANSFORMERS_OFFLINE", "1")
    log_path = OUT_DIR / "block25_graphban_run.log"
    try:
        with log_path.open("w", encoding="utf-8") as log:
            log.write(" ".join(command) + "\n\n")
            log.flush()
            result = subprocess.run(
                command,
                cwd=str(GRAPHBAN_DIR),
                stdout=log,
                stderr=subprocess.STDOUT,
                text=True,
                env=env,
                timeout=7200,
            )
        generated = model_dir / save_name
        if result.returncode != 0 or not generated.exists():
            raise RuntimeError(f"GraphBAN prediction failed. See log: {log_path}")
        shutil.copy2(generated, raw_pred)
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)
    return raw_pred


def merge_scores(raw_pred_path: Path, meta_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    pred = pd.read_csv(raw_pred_path)
    meta = pd.read_csv(meta_path, sep="\t")
    if len(pred) != len(meta):
        raise ValueError(f"Prediction/meta row mismatch: {len(pred)} vs {len(meta)}")

    score_col = "predicted_value" if "predicted_value" in pred.columns else pred.columns[-1]
    all_df = meta.copy()
    all_df["GraphBAN_score"] = pd.to_numeric(pred[score_col], errors="coerce")
    pred_cols = [c for c in pred.columns if re.fullmatch(r"pred\d+", str(c))]
    for col in pred_cols:
        all_df[col] = pd.to_numeric(pred[col], errors="coerce")
    if pred_cols:
        all_df["GraphBAN_sd"] = all_df[pred_cols].std(axis=1, ddof=1)
    else:
        all_df["GraphBAN_sd"] = 0.0
    all_df = all_df.dropna(subset=["GraphBAN_score"]).sort_values("GraphBAN_score", ascending=False)
    key_df = all_df[all_df["GraphBAN_score"] > 0.7].copy()
    top_df = all_df.head(10).copy()
    top3_df = all_df.head(3).copy()

    all_df.to_csv(DATA_DIR / "block25_graphban_all_pairs_with_score.tsv", sep="\t", index=False)
    key_df.to_csv(DATA_DIR / "block25_graphban_key_pairs_score_gt_0.7.tsv", sep="\t", index=False)
    top_df.to_csv(DATA_DIR / "block25_graphban_top_pairs.tsv", sep="\t", index=False)
    top_df.to_csv(DATA_DIR / "block25_graphban_top10_pairs.tsv", sep="\t", index=False)
    top3_df.to_csv(DATA_DIR / "block25_graphban_top3_for_block26_docking.tsv", sep="\t", index=False)
    return all_df, key_df, top_df


def draw_network(ax, key_df: pd.DataFrame, all_df: pd.DataFrame | None = None) -> None:
    ax.set_title("C. Key drug-prognostic gene network (Score > 0.7)", fontsize=15, weight="bold")
    show_df = key_df.copy()
    if len(show_df) > 90:
        show_df = show_df.head(90)
    if show_df.empty:
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        max_score = float(all_df["GraphBAN_score"].max()) if all_df is not None and not all_df.empty else float("nan")
        ax.text(
            0.5,
            0.68,
            "0 key pairs passed Score > 0.7",
            ha="center",
            va="center",
            fontsize=15,
            weight="bold",
        )
        ax.text(
            0.5,
            0.42,
            "The prespecified threshold was applied strictly, so no key network edge is drawn.",
            ha="center",
            va="center",
            fontsize=9.5,
            color="#555555",
        )
        if not math.isnan(max_score):
            ax.plot([0.18, 0.82], [0.24, 0.24], color="#d1d5db", linewidth=5, solid_capstyle="round")
            ax.scatter([0.18 + 0.64 * max_score], [0.24], s=140, color="#C23B52", zorder=3)
            ax.scatter([0.18 + 0.64 * 0.7], [0.24], s=140, color="#333333", marker="|", linewidth=3, zorder=3)
            ax.text(0.18 + 0.64 * max_score, 0.14, f"max {max_score:.4f}", ha="center", fontsize=9, color="#8B1E2D")
            ax.text(0.18 + 0.64 * 0.7, 0.31, "cutoff 0.7", ha="center", fontsize=9, color="#333333")
        ax.axis("off")
        return

    g = nx.Graph()
    for _, row in show_df.iterrows():
        drug = str(row["drug_base"])
        gene = str(row["gene"])
        score = float(row["GraphBAN_score"])
        g.add_node(drug, node_type="drug")
        g.add_node(gene, node_type="gene")
        g.add_edge(drug, gene, weight=score)

    drugs = sorted([n for n, d in g.nodes(data=True) if d["node_type"] == "drug"])
    genes = sorted([n for n, d in g.nodes(data=True) if d["node_type"] == "gene"])
    pos = {}
    for i, drug in enumerate(drugs):
        pos[drug] = (0, i)
    for i, gene in enumerate(genes):
        pos[gene] = (1, i * max(1, len(drugs) / max(1, len(genes))))

    widths = [1.0 + 4.0 * g[u][v]["weight"] for u, v in g.edges()]
    nx.draw_networkx_edges(g, pos, ax=ax, width=widths, alpha=0.35, edge_color="#5b6472")
    nx.draw_networkx_nodes(
        g,
        pos,
        nodelist=drugs,
        node_color="#C23B52",
        node_size=520,
        edgecolors="white",
        linewidths=1.2,
        ax=ax,
    )
    nx.draw_networkx_nodes(
        g,
        pos,
        nodelist=genes,
        node_color="#2F6DAE",
        node_size=700,
        edgecolors="white",
        linewidths=1.2,
        ax=ax,
    )
    for node, (x, y) in pos.items():
        if node in drugs:
            ax.text(x - 0.04, y, node, ha="right", va="center", fontsize=7.2, weight="bold")
        else:
            ax.text(x + 0.04, y, node, ha="left", va="center", fontsize=10, weight="bold", color="#174A7A")
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(-1, max(len(drugs), len(genes)) + 1)
    ax.axis("off")


def draw_dotplot(ax, key_df: pd.DataFrame) -> None:
    ax.set_title("Key pairs with GraphBAN Score > 0.7", fontsize=15, weight="bold")
    df = key_df.head(60).copy()
    if df.empty:
        ax.text(0.5, 0.55, "No Score > 0.7 pair", ha="center", va="center", fontsize=14, weight="bold")
        ax.text(
            0.5,
            0.42,
            "The key-pair table is header-only because no pair passed the threshold.",
            ha="center",
            va="center",
            fontsize=9.5,
            color="#555555",
        )
        ax.axis("off")
        return
    drug_order = df.groupby("drug_base")["GraphBAN_score"].max().sort_values().index.tolist()
    gene_order = df.groupby("gene")["GraphBAN_score"].max().sort_values(ascending=False).index.tolist()
    df["drug_base"] = pd.Categorical(df["drug_base"], categories=drug_order, ordered=True)
    df["gene"] = pd.Categorical(df["gene"], categories=gene_order, ordered=True)
    size = 90 + (df["GraphBAN_score"] - 0.7) / max(0.001, (df["GraphBAN_score"].max() - 0.7)) * 520
    sc = ax.scatter(
        df["gene"],
        df["drug_base"],
        s=size,
        c=df["GraphBAN_score"],
        cmap="YlOrRd",
        vmin=0.7,
        vmax=max(1.0, df["GraphBAN_score"].max()),
        edgecolors="#202020",
        linewidths=0.5,
    )
    ax.set_xlabel("Block15 prognostic gene", weight="bold")
    ax.set_ylabel("Block24 differential drug", weight="bold")
    ax.grid(True, color="#e5e7eb", linewidth=0.7)
    ax.set_axisbelow(True)
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontsize(8.5)
        tick.set_fontweight("bold")
    plt.colorbar(sc, ax=ax, label="GraphBAN score", fraction=0.046, pad=0.04)


def draw_summary_panel(ax, all_df: pd.DataFrame, key_df: pd.DataFrame) -> None:
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    genes = ", ".join(sorted(all_df["gene"].astype(str).unique()))
    rows = [
        ("Block15 prognostic genes", genes),
        ("Block24 drugs with valid SMILES", f"{all_df['drug'].nunique()}"),
        ("GraphBAN drug-gene pairs", f"{len(all_df)}"),
        ("Prespecified key-pair cutoff", "Score > 0.7"),
        ("Pairs passing cutoff", f"{len(key_df)}"),
        ("Highest score", f"{all_df['GraphBAN_score'].max():.4f}"),
    ]
    ax.text(0.0, 0.98, "A. Inputs and strict threshold", fontsize=15, weight="bold", va="top")
    y = 0.82
    for label, value in rows:
        ax.text(0.02, y, label, fontsize=10.5, color="#4b5563", va="center")
        ax.text(0.58, y, value, fontsize=11, weight="bold", va="center")
        ax.plot([0.02, 0.96], [y - 0.065, y - 0.065], color="#e5e7eb", linewidth=0.8)
        y -= 0.13


def draw_score_distribution(ax, all_df: pd.DataFrame) -> None:
    scores = all_df["GraphBAN_score"].dropna()
    ax.hist(scores, bins=32, color="#8fb3c9", edgecolor="white", alpha=0.92)
    ax.axvline(0.6, color="#e33b2e", linestyle="--", linewidth=1.3, label="Score = 0.6")
    ax.axvline(0.5, color="#707b8c", linestyle=":", linewidth=1.3, label="Score = 0.5")
    summary = f"Score >= 0.6: {(scores >= 0.6).sum()}\nScore >= 0.5: {(scores >= 0.5).sum()}\nTotal pairs: {len(scores)}"
    ax.text(0.03, 0.93, summary, transform=ax.transAxes, va="top", fontsize=8.1, bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#ccd5df"))
    ax.set_xlim(0, 1)
    ax.set_xlabel("Mean GraphBAN prediction score", weight="bold")
    ax.set_ylabel("Count", weight="bold")
    ax.set_title("Distribution of prediction scores", fontsize=10.5, weight="bold")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.7)
    ax.set_axisbelow(True)
    ax.text(-0.16, 1.04, "D", transform=ax.transAxes, fontsize=18, weight="bold")


def draw_rank(ax, top_df: pd.DataFrame) -> None:
    df = top_df.head(10).copy().sort_values("GraphBAN_score")
    labels = df["drug_base"].astype(str) + " + " + df["gene"].astype(str)
    gene_colors = {"PLOD1": "#be4f58", "LAMB1": "#d38a5d", "RAC1": "#4f7fb8", "VEGFA": "#5aa469", "ITGA2": "#8a63b8"}
    colors = [gene_colors.get(gene, "#4f7fb8") for gene in df["gene"].astype(str)]
    xerr = df["GraphBAN_sd"].fillna(0.0) if "GraphBAN_sd" in df.columns else None
    ax.barh(labels, df["GraphBAN_score"], xerr=xerr, color=colors, alpha=0.96, error_kw=dict(ecolor="#444444", lw=1.0, capsize=2.2))
    ax.axvline(0.6, color="#e33b2e", linestyle="--", linewidth=1.1)
    ax.axvline(0.5, color="#707b8c", linestyle=":", linewidth=1.1)
    ax.set_xlim(0, 0.82)
    ax.set_xlabel("Mean GraphBAN prediction score", weight="bold")
    ax.set_title("Top10 exploratory GraphBAN-ranked pairs", fontsize=10.5, weight="bold")
    ax.grid(axis="x", color="#e5e7eb", linewidth=0.7)
    ax.set_axisbelow(True)
    for tick in ax.get_yticklabels():
        tick.set_fontsize(7.4)
    for y, value in enumerate(df["GraphBAN_score"]):
        ax.text(value + 0.012, y, f"{value:.3f}", va="center", fontsize=7.0, weight="bold", color="#111111")
    ax.text(-0.16, 1.04, "A", transform=ax.transAxes, fontsize=18, weight="bold")


def draw_score_matrix(ax, all_df: pd.DataFrame, top_df: pd.DataFrame) -> None:
    top_drugs = list(dict.fromkeys(top_df["drug_base"].astype(str).tolist()))
    preferred_gene_order = ["ITGA2", "LAMB1", "PLOD1", "RAC1", "VEGFA"]
    genes = [g for g in preferred_gene_order if g in set(all_df["gene"].astype(str))]
    genes += sorted(set(all_df["gene"].astype(str)) - set(genes))
    matrix = (
        all_df[all_df["drug_base"].isin(top_drugs)]
        .pivot_table(index="drug_base", columns="gene", values="GraphBAN_score", aggfunc="max")
        .reindex(index=top_drugs, columns=genes)
    )
    sd_matrix = None
    if "GraphBAN_sd" in all_df.columns:
        sd_matrix = (
            all_df[all_df["drug_base"].isin(top_drugs)]
            .pivot_table(index="drug_base", columns="gene", values="GraphBAN_sd", aggfunc="max")
            .reindex(index=top_drugs, columns=genes)
        )
    im = ax.imshow(matrix.values, cmap="RdYlBu_r", vmin=0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=45, ha="right", fontsize=8, weight="bold")
    ax.set_yticks(range(len(top_drugs)))
    ax.set_yticklabels(top_drugs, fontsize=7.2)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            val = matrix.iloc[i, j]
            if pd.notna(val):
                sd = sd_matrix.iloc[i, j] if sd_matrix is not None else np.nan
                label = f"{val:.2f}" if pd.isna(sd) or sd == 0 else f"{val:.2f}\n±{sd:.2f}"
                ax.text(j, i, label, ha="center", va="center", fontsize=6.4, color="#111111", weight="bold")
    ax.set_title(f"GraphBAN prediction score matrix\n{len(top_drugs)} drugs x {len(genes)} final prognostic genes", fontsize=10.5, weight="bold")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(top_drugs), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.4)
    ax.tick_params(which="minor", bottom=False, left=False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Mean prediction score", weight="bold", fontsize=8)
    ax.text(-0.13, 1.04, "B", transform=ax.transAxes, fontsize=18, weight="bold")


def draw_stability(ax, top_df: pd.DataFrame) -> None:
    df = top_df.head(10).copy().sort_values("GraphBAN_score")
    labels = df["drug_base"].astype(str) + " + " + df["gene"].astype(str)
    pred_cols = [c for c in df.columns if re.fullmatch(r"pred\d+", str(c))]
    y_positions = np.arange(len(df))
    if pred_cols:
        for y, (_, row) in zip(y_positions, df.iterrows()):
            vals = pd.to_numeric(row[pred_cols], errors="coerce").dropna().astype(float).values
            if len(vals):
                ax.scatter(vals, np.full(len(vals), y), s=16, color="#555555", alpha=0.72, zorder=3)
                ax.plot([vals.min(), vals.max()], [y, y], color="#c96d73", linewidth=1.7, alpha=0.85)
                ax.scatter([row["GraphBAN_score"]], [y], marker="D", s=24, color="#d33f49", edgecolor="white", linewidth=0.4, zorder=4)
    else:
        ax.scatter(df["GraphBAN_score"], y_positions, s=24, color="#d33f49")
    ax.axvline(0.6, color="#e33b2e", linestyle="--", linewidth=1.1)
    ax.axvline(0.5, color="#707b8c", linestyle=":", linewidth=1.1)
    ax.set_xlim(0, 1)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(labels, fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("Prediction score", weight="bold")
    ax.set_title("Prediction stability\nfive BindingDB-trained checkpoints", fontsize=10.5, weight="bold")
    ax.grid(axis="x", color="#e5e7eb", linewidth=0.7)
    ax.set_axisbelow(True)
    ax.text(-0.16, 1.04, "C", transform=ax.transAxes, fontsize=18, weight="bold")


def draw_drug_structures(ax, top_df: pd.DataFrame) -> None:
    ax.set_title("Representative candidate drug structures", fontsize=10.5, weight="bold")
    ax.axis("off")
    if Chem is None or Draw is None:
        ax.text(0.5, 0.5, "RDKit unavailable", ha="center", va="center", weight="bold")
        return
    unique = top_df.drop_duplicates("drug_base").head(4).copy()
    mols = []
    legends = []
    for _, row in unique.iterrows():
        mol = Chem.MolFromSmiles(str(row["SMILES"]))
        if mol is not None:
            mols.append(mol)
            legends.append(f"{row['drug_base']}\nScore {row['GraphBAN_score']:.3f}")
    if not mols:
        ax.text(0.5, 0.5, "No valid structures", ha="center", va="center", weight="bold")
        return
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(245, 190), legends=legends)
    ax.imshow(np.asarray(img))
    ax.axis("off")
    ax.text(-0.05, 1.03, "E", transform=ax.transAxes, fontsize=18, weight="bold")


def draw_figures(all_df: pd.DataFrame, key_df: pd.DataFrame, top_df: pd.DataFrame) -> None:
    def save_single_panel(filename: str, draw_func, figsize: tuple[float, float]) -> None:
        fig_single, ax_single = plt.subplots(figsize=figsize)
        draw_func(ax_single)
        fig_single.tight_layout()
        fig_single.savefig(FIG_DIR / f"{filename}.png", dpi=320, bbox_inches="tight", facecolor="white")
        fig_single.savefig(FIG_DIR / f"{filename}.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig_single)

    fig = plt.figure(figsize=(17.5, 10.2), constrained_layout=False)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1.0], width_ratios=[1.12, 1.18, 1.03], wspace=0.40, hspace=0.46)
    ax_rank = fig.add_subplot(gs[0, 0])
    ax_matrix = fig.add_subplot(gs[0, 1])
    ax_stability = fig.add_subplot(gs[0, 2])
    ax_dist = fig.add_subplot(gs[1, 0])
    ax_struct = fig.add_subplot(gs[1, 1:3])
    draw_rank(ax_rank, top_df)
    draw_score_matrix(ax_matrix, all_df, top_df)
    draw_stability(ax_stability, top_df)
    draw_score_distribution(ax_dist, all_df)
    draw_drug_structures(ax_struct, top_df)
    fig.suptitle(
        "Block 25. GraphBAN-based prioritization of drug-prognostic gene interactions",
        fontsize=16,
        weight="bold",
        y=0.982,
    )
    fig.savefig(FIG_DIR / "Block25_master_figure.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / "Block25_master_figure.pdf", bbox_inches="tight", facecolor="white")
    shutil.copy2(FIG_DIR / "Block25_master_figure.png", FIG_DIR / "Block25_master_clean.png")
    shutil.copy2(FIG_DIR / "Block25_master_figure.pdf", FIG_DIR / "Block25_master_clean.pdf")
    plt.close(fig)

    save_single_panel(
        "Block25_panel_A_top10_ranked_pairs",
        lambda ax: draw_rank(ax, top_df),
        (8.0, 5.8),
    )
    save_single_panel(
        "Block25_panel_B_score_matrix",
        lambda ax: draw_score_matrix(ax, all_df, top_df),
        (7.8, 5.8),
    )
    save_single_panel(
        "Block25_panel_C_checkpoint_stability",
        lambda ax: draw_stability(ax, top_df),
        (7.8, 5.8),
    )
    save_single_panel(
        "Block25_panel_D_score_distribution",
        lambda ax: draw_score_distribution(ax, all_df),
        (6.8, 4.8),
    )
    save_single_panel(
        "Block25_panel_E_representative_drug_structures",
        lambda ax: draw_drug_structures(ax, top_df),
        (10.0, 4.8),
    )

    fig2, ax2 = plt.subplots(figsize=(10.5, max(6, min(18, 0.3 * max(1, key_df["drug_base"].nunique()) + 3))))
    draw_network(ax2, key_df, all_df)
    fig2.tight_layout()
    fig2.savefig(FIG_DIR / "Block25_graphban_key_drug_gene_network.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig2.savefig(FIG_DIR / "Block25_graphban_key_drug_gene_network.pdf", bbox_inches="tight", facecolor="white")
    shutil.copy2(FIG_DIR / "Block25_graphban_key_drug_gene_network.png", FIG_DIR / "Block25_panel_F_key_drug_gene_network.png")
    shutil.copy2(FIG_DIR / "Block25_graphban_key_drug_gene_network.pdf", FIG_DIR / "Block25_panel_F_key_drug_gene_network.pdf")
    plt.close(fig2)

    fig3, ax3 = plt.subplots(figsize=(8.8, max(5.8, min(16, 0.28 * max(1, len(key_df.head(60))) + 2))))
    draw_dotplot(ax3, key_df)
    fig3.tight_layout()
    fig3.savefig(FIG_DIR / "Block25_graphban_key_pairs_dotplot.png", dpi=320, bbox_inches="tight", facecolor="white")
    fig3.savefig(FIG_DIR / "Block25_graphban_key_pairs_dotplot.pdf", bbox_inches="tight", facecolor="white")
    shutil.copy2(FIG_DIR / "Block25_graphban_key_pairs_dotplot.png", FIG_DIR / "Block25_panel_G_key_pairs_dotplot.png")
    shutil.copy2(FIG_DIR / "Block25_graphban_key_pairs_dotplot.pdf", FIG_DIR / "Block25_panel_G_key_pairs_dotplot.pdf")
    plt.close(fig3)


def write_summary(
    genes: pd.DataFrame,
    drugs: pd.DataFrame,
    smiles_df: pd.DataFrame,
    missing_df: pd.DataFrame,
    all_df: pd.DataFrame,
    key_df: pd.DataFrame,
    top_df: pd.DataFrame,
    raw_pred: Path,
) -> None:
    top = top_df.iloc[0]
    lines = [
        "method\tGraphBAN inductive prediction using BindingDB-trained checkpoints",
        f"graphban_repo\t{PROJECT_ROOT / 'GraphBAN'}",
        f"training_checkpoint_source\t{GRAPHBAN_MODEL_ROOT}",
        f"block15_gene_source\t{BLOCK15_FINAL_GENES}",
        f"block15_final_prognostic_genes\t{','.join(genes['gene'].tolist())}",
        f"block24_differential_drug_source\t{BLOCK24_DIFF_DRUGS}",
        f"n_block24_differential_drugs\t{len(drugs)}",
        f"n_drugs_with_valid_smiles\t{len(smiles_df)}",
        f"n_drugs_without_smiles\t{len(missing_df)}",
        f"n_prognostic_genes\t{len(genes)}",
        f"n_graphban_pairs\t{len(all_df)}",
        f"score_threshold\t>0.7",
        f"n_key_pairs_score_gt_0.7\t{len(key_df)}",
        f"max_score\t{all_df['GraphBAN_score'].max():.6f}",
        f"mean_score\t{all_df['GraphBAN_score'].mean():.6f}",
        f"top_pair\t{top['drug_base']}|{top['gene']}",
        f"top_score\t{top['GraphBAN_score']:.6f}",
        "result_interpretation\tNo high-confidence drug-prognostic gene pair passed the prespecified cutoff (Score > 0.7).",
        "handling\tKeep the key-pair table and key network as negative under the specified method; show top-ranked pairs only as exploratory ranking, not as key interactions.",
        f"raw_prediction_file\t{raw_pred}",
        f"all_pairs_table\t{DATA_DIR / 'block25_graphban_all_pairs_with_score.tsv'}",
        f"key_pairs_table\t{DATA_DIR / 'block25_graphban_key_pairs_score_gt_0.7.tsv'}",
        f"top_pairs_table\t{DATA_DIR / 'block25_graphban_top_pairs.tsv'}",
        f"top10_candidate_table\t{DATA_DIR / 'block25_graphban_top10_pairs.tsv'}",
        f"top3_for_block26_docking\t{DATA_DIR / 'block25_graphban_top3_for_block26_docking.tsv'}",
        f"master_figure\t{FIG_DIR / 'Block25_master_figure.png'}",
        f"individual_panels\tBlock25_panel_A_top10_ranked_pairs.png/.pdf,Block25_panel_B_score_matrix.png/.pdf,Block25_panel_C_checkpoint_stability.png/.pdf,Block25_panel_D_score_distribution.png/.pdf,Block25_panel_E_representative_drug_structures.png/.pdf,Block25_panel_F_key_drug_gene_network.png/.pdf,Block25_panel_G_key_pairs_dotplot.png/.pdf",
        f"key_network_figure\t{FIG_DIR / 'Block25_graphban_key_drug_gene_network.png'}",
        f"dotplot_figure\t{FIG_DIR / 'Block25_graphban_key_pairs_dotplot.png'}",
    ]
    (OUT_DIR / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (OUT_DIR / "summary_graphban.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = f"""# Block25 GraphBAN virtual screening

This block follows the analysis plan method:

- Use prognostic genes obtained from Block15.
- Use differential chemotherapy drugs obtained from Block24.
- Input drug SMILES and protein sequences into GraphBAN.
- Keep drug-prognostic gene pairs with GraphBAN Score > 0.7.
- Draw the key drug-prognostic gene network.

## Inputs

- Block15 final prognostic-model genes: {', '.join(genes['gene'].tolist())}
- Block24 differential drugs with P < 0.05: {len(drugs)}
- Drugs with valid SMILES used by GraphBAN: {len(smiles_df)}
- Drugs without retrievable/valid SMILES: {len(missing_df)}

## Method

GraphBAN was run in inductive prediction mode using the local GraphBAN code and
BindingDB-trained checkpoints. Drug structures were represented by SMILES, and
protein targets were represented by UniProt protein sequences.

The final key pairs were defined strictly as GraphBAN Score > 0.7.

## Results

- GraphBAN input pairs: {len(all_df)}
- Key pairs with Score > 0.7: {len(key_df)}
- Top pair: {top['drug_base']} - {top['gene']} (Score = {top['GraphBAN_score']:.4f})

## Interpretation and handling

The low scores are expected under this strict task definition. Block24 identifies
drugs with differential predicted sensitivity between risk groups, whereas
GraphBAN predicts direct drug-protein interaction likelihood. The Block15
prognostic genes may be prognosis-, matrix-, or microenvironment-related genes,
but they are not necessarily direct binding targets of the Block24 drugs.

Therefore, this block is handled as a true negative result under the specified method:

- The prespecified cutoff Score > 0.7 is not lowered.
- The key-pair table is kept empty because no pair passed the cutoff.
- The key network figure explicitly reports that 0 key pairs passed Score > 0.7.
- Block25 displays the GraphBAN Top10 candidates as exploratory ranking.
- Block26 uses the Top3 ranked pairs for molecular docking.
- The Top10/Top3 candidates are not reported as high-confidence key interactions
  unless they pass additional downstream validation.

Recommended result sentence:

GraphBAN did not identify high-confidence drug-prognostic gene pairs using the
predefined cutoff Score > 0.7. The top-ranked predicted pair was
{top['drug_base']} - {top['gene']} with a score of {top['GraphBAN_score']:.4f},
which did not meet the threshold for key interactions.

## Outputs

- All GraphBAN scores:
  `{DATA_DIR / 'block25_graphban_all_pairs_with_score.tsv'}`
- Key pairs with Score > 0.7:
  `{DATA_DIR / 'block25_graphban_key_pairs_score_gt_0.7.tsv'}`
- GraphBAN Top10 candidate pairs:
  `{DATA_DIR / 'block25_graphban_top10_pairs.tsv'}`
- GraphBAN Top3 pairs for Block26 docking:
  `{DATA_DIR / 'block25_graphban_top3_for_block26_docking.tsv'}`
- Master figure:
  `{FIG_DIR / 'Block25_master_figure.png'}`
- Individual panels:
  `{FIG_DIR / 'Block25_panel_A_top10_ranked_pairs.png'}`
  `{FIG_DIR / 'Block25_panel_B_score_matrix.png'}`
  `{FIG_DIR / 'Block25_panel_C_checkpoint_stability.png'}`
  `{FIG_DIR / 'Block25_panel_D_score_distribution.png'}`
  `{FIG_DIR / 'Block25_panel_E_representative_drug_structures.png'}`
  `{FIG_DIR / 'Block25_panel_F_key_drug_gene_network.png'}`
  `{FIG_DIR / 'Block25_panel_G_key_pairs_dotplot.png'}`
- Key network figure:
  `{FIG_DIR / 'Block25_graphban_key_drug_gene_network.png'}`
"""
    (OUT_DIR / "README.md").write_text(readme, encoding="utf-8")


def copy_code() -> None:
    shutil.copy2(Path(__file__), CODE_DIR / Path(__file__).name)


def cleanup_old_artifacts() -> None:
    old_names = [
        "block25_drug_gene_proximity.tsv",
        "block25_drug_target_edges.tsv",
        "block25_drug_target_priority.tsv",
        "block25_dti.tsv",
        "block25_graphban_4gene_predictions.tsv",
        "block25_graphban_dti_network.tsv",
        "block25_graphban_dti_predictions.tsv",
        "block25_graphban_inductive_5seed.tsv",
        "block25_graphban_input_4gene.csv",
        "block25_graphban_input_summary.txt",
        "block25_pathway_summary.tsv",
        "block25_drug_smiles_checked.tsv",
        "block25_protein_sequences_checked.tsv",
        "test_write.tsv",
    ]
    for name in old_names:
        path = DATA_DIR / name
        if path.exists():
            path.unlink()
    for name in [
        "Block25_graphban_6panel_real_results.png",
        "Block25_graphban_6panel_real_results.pdf",
    ]:
        path = FIG_DIR / name
        if path.exists():
            path.unlink()
    for name in [
        "draw_block25_graphban_6panel_real.py",
        "draw_block25_graphban_dotplot.py",
        "graphban_model.py",
        "prepare_block25_graphban_input.py",
        "run_block25_figure_final.py",
        "run_block25_graphban_score_network.py",
        "run_graphban_inductive_5seed.py",
        "run_graphban_predict.py",
    ]:
        path = CODE_DIR / name
        if path.exists():
            path.unlink()
    for path in OUT_DIR.rglob(".DS_Store"):
        path.unlink()
    temp_model_dir = DATA_DIR / "graphban_bindingdb_5model_ensemble"
    if temp_model_dir.exists():
        shutil.rmtree(temp_model_dir)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh-smiles", action="store_true", help="Ignore the local PubChem query cache.")
    parser.add_argument("--force-graphban", action="store_true", help="Re-run GraphBAN even if raw predictions exist.")
    parser.add_argument("--prepare-only", action="store_true", help="Prepare GraphBAN input but do not run prediction.")
    args = parser.parse_args()

    mkdirs()
    genes, drugs, _ = read_block_inputs()
    smiles_df, missing_df = build_drug_smiles(drugs, refresh=args.refresh_smiles)
    proteins = build_protein_sequences(genes)
    input_path, meta_path = build_graphban_input(smiles_df, proteins)

    input_summary = {
        "block15_final_genes": genes["gene"].tolist(),
        "n_block24_differential_drugs": int(len(drugs)),
        "n_valid_smiles": int(len(smiles_df)),
        "n_missing_smiles": int(len(missing_df)),
        "n_proteins": int(len(proteins)),
        "n_graphban_pairs": int(len(smiles_df) * len(proteins)),
        "graphban_input": str(input_path),
        "pair_meta": str(meta_path),
    }
    (DATA_DIR / "block25_graphban_input_summary.json").write_text(
        json.dumps(input_summary, indent=2),
        encoding="utf-8",
    )
    if args.prepare_only:
        print(json.dumps(input_summary, indent=2))
        copy_code()
        return

    raw_pred = run_graphban(input_path, force=args.force_graphban)
    all_df, key_df, top_df = merge_scores(raw_pred, meta_path)
    draw_figures(all_df, key_df, top_df)
    write_summary(genes, drugs, smiles_df, missing_df, all_df, key_df, top_df, raw_pred)
    cleanup_old_artifacts()
    copy_code()
    print("Done.")
    print(f"Genes: {', '.join(genes['gene'].tolist())}")
    print(f"Block24 differential drugs: {len(drugs)}")
    print(f"Valid SMILES: {len(smiles_df)}")
    print(f"GraphBAN pairs: {len(all_df)}")
    print(f"Score > 0.7 pairs: {len(key_df)}")
    print(f"Top pair: {top_df.iloc[0]['drug_base']} - {top_df.iloc[0]['gene']} = {top_df.iloc[0]['GraphBAN_score']:.4f}")
    print(f"Figure: {FIG_DIR / 'Block25_master_figure.png'}")


if __name__ == "__main__":
    main()
