#!/usr/bin/env python3
"""
Block29: Geneformer expression-zeroing virtual knockdown.
"""
import torch, numpy as np, pandas as pd, gzip, pickle, os
from pathlib import Path
from scipy import stats
from transformers import BertModel
import warnings; warnings.filterwarnings("ignore")

def find_project_root() -> Path:
    for start in [Path(__file__).resolve(), Path.cwd().resolve()]:
        base = start if start.is_dir() else start.parent
        for path in [base, *base.parents]:
            if (path / "analysis").is_dir() and (path / "data").is_dir():
                return path
    raise FileNotFoundError("Could not locate the project root.")


PROJ = find_project_root()
BD = PROJ / "results/block29_virtual_perturbation"
COUNT_FILE = str(PROJ / "data/single_cell_gse149614/GSE149614_HCC.scRNAseq.S71915.count.txt.gz")
(BD / "figures").mkdir(exist_ok=True)
(BD / "data").mkdir(exist_ok=True)

GF_CACHE = os.path.expanduser(
    "~/.cache/huggingface/hub/models--ctheodoris--Geneformer/"
    "snapshots/ad8f66dfcda3ebbd148d916c01f31339c5b95a15"
)

PG = pd.read_csv(
    PROJ / "results/block15_101_machine_learning/data/block15_final_model_features.tsv",
    sep="\t",
)["gene_symbol"].astype(str).tolist()
N_GENES_GF = 1000
N_CELLS_GF = 300
device = torch.device("mps" if torch.backends.mps.is_available() else "cpu")

print("=" * 60)
print("Geneformer — Expression-Zeroing KD (Per Spec)")
print("=" * 60)

# ---- 1. Load token resources ----
print("\n[1] Loading dictionaries...")
with open(os.path.join(GF_CACHE, "geneformer/token_dictionary_gc104M.pkl"), "rb") as f:
    token_dict = pickle.load(f)
with open(os.path.join(GF_CACHE, "geneformer/gene_name_id_dict_gc104M.pkl"), "rb") as f:
    name_to_ensembl = pickle.load(f)

for pg in PG:
    ensg = name_to_ensembl.get(pg, "N/A")
    tid = token_dict.get(ensg, "N/A")
    print(f"    {pg}: {ensg} -> token {tid}")

# ---- 2. Select genes & load expression ----
print("\n[2] Selecting genes...")
with gzip.open(COUNT_FILE, "rt") as f:
    header = f.readline().strip().split("\t")
    all_cells = header[1:]
    gene_variances = {}
    for line in f:
        parts = line.strip().split("\t")
        gene = parts[0]
        vals = np.array(parts[1:], dtype=np.float32)
        if gene not in PG:
            gene_variances[gene] = np.var(np.log1p(vals))
        if len(gene_variances) >= 30000:
            break

sorted_hvg = sorted(gene_variances.items(), key=lambda x: x[1], reverse=True)
gf_genes = list(PG)
for g, v in sorted_hvg:
    if len(gf_genes) >= N_GENES_GF:
        break
    if g in name_to_ensembl and name_to_ensembl[g] in token_dict and g not in gf_genes:
        gf_genes.append(g)
print(f"    {len(gf_genes)} mappable genes")

with gzip.open(COUNT_FILE, "rt") as f:
    f.readline()
    gf_expr_dict = {}
    gf_set = set(gf_genes)
    for line in f:
        parts = line.strip().split("\t")
        gene = parts[0]
        if gene in gf_set:
            gf_expr_dict[gene] = np.array(parts[1:], dtype=np.float32)
        if len(gf_expr_dict) == len(gf_set):
            break

gf_expr_mat = np.column_stack([gf_expr_dict[g] for g in gf_genes])
print(f"    Matrix: {gf_expr_mat.shape}")

# ---- 3. Subsample cells (with cell type labels for functional analysis) ----
print("\n[3] Subsampling cells with metadata...")
meta = pd.read_csv(
    str(PROJ / "results/block01_scrna_processing_annotation/data/block01_umap_coordinates.tsv"),
    sep="\t", usecols=["cell_id", "celltype", "site"]
)
fb_states = pd.read_csv(
    str(PROJ / "results/block04_key_cell_state_partition/data/block04_key_cell_scores_with_states.tsv.gz"),
    sep="\t", usecols=["Cell", "MechanicalState"]
).rename(columns={"Cell": "cell_id"})
meta = meta.merge(fb_states, on="cell_id", how="left")
meta["MechanicalState"] = meta["MechanicalState"].fillna("Other")

# Sample cells weighted toward fibroblasts
fb_ids = meta[meta["celltype"] == "Fibroblast"]["cell_id"].tolist()
other_ids = meta[meta["celltype"] != "Fibroblast"]["cell_id"].tolist()
fb_in_matrix = [c for c in fb_ids if c in all_cells]
other_in_matrix = [c for c in other_ids if c in all_cells]

np.random.seed(42)
n_fb = min(120, len(fb_in_matrix))
n_other = N_CELLS_GF - n_fb
fb_sub = np.random.choice(fb_in_matrix, n_fb, replace=False)
other_sub = np.random.choice(other_in_matrix, n_other, replace=False)
cells_gf = list(fb_sub) + list(other_sub)
cell_idx_gf = [all_cells.index(c) for c in cells_gf if c in all_cells]
expr_gf = gf_expr_mat[cell_idx_gf, :]
nc, ng = expr_gf.shape

# Cell metadata for functional analysis
cell_meta = meta[meta["cell_id"].isin(cells_gf)].set_index("cell_id").loc[cells_gf]
print(f"    {nc} cells: {cell_meta['celltype'].value_counts().to_dict()}")

# ---- 4. Tokenize: rank encoding ----
print("\n[4] Rank encoding...")
expr_log = np.log1p(expr_gf)
# Rank: 0 = lowest expression
expr_ranked = np.argsort(np.argsort(expr_log, axis=1), axis=1)
gene_token_ids = np.array(
    [token_dict.get(name_to_ensembl.get(g, ""), 0) for g in gf_genes],
    dtype=np.int64
)

cls_id, eos_id = 2, 3

def build_input(ranked, tokens, max_len=2048):
    n_cells, n_genes = ranked.shape
    input_ids = np.zeros((n_cells, max_len), dtype=np.int64)
    mask = np.zeros((n_cells, max_len), dtype=np.int64)
    for i in range(n_cells):
        sort_idx = np.argsort(ranked[i])[::-1]  # descending rank
        seq = np.concatenate([[cls_id], tokens[sort_idx][:max_len-2], [eos_id]])
        sl = len(seq)
        input_ids[i, :sl] = seq
        mask[i, :sl] = 1
    return input_ids, mask

input_ids_orig, attn_mask_orig = build_input(expr_ranked, gene_token_ids)
max_len = input_ids_orig.shape[1]
print(f"    Input shape: {input_ids_orig.shape}")

# ---- 5. Load model ----
print("\n[5] Loading Geneformer 316M...")
model = BertModel.from_pretrained("ctheodoris/Geneformer", trust_remote_code=True)
model = model.to(dtype=torch.float16, device=device)
model.eval()
print(f"    Loaded on {device}")

# ---- 6. Encode original cells ----
print(f"\n[6] Encoding {nc} cells...")
bs = 16
emb_orig_list = []
tok_emb_orig_list = []
with torch.no_grad():
    for i in range(0, nc, bs):
        batch_ids = torch.tensor(input_ids_orig[i:i+bs]).to(device)
        batch_mask = torch.tensor(attn_mask_orig[i:i+bs]).to(device)
        out = model(input_ids=batch_ids, attention_mask=batch_mask)
        emb_orig_list.append(out.last_hidden_state.mean(dim=1).cpu().numpy())
        tok_emb_orig_list.append(out.last_hidden_state.cpu().numpy())
emb_orig = np.vstack(emb_orig_list)
tok_emb_orig = np.concatenate(tok_emb_orig_list, axis=0)
print(f"    Cell embeddings: {emb_orig.shape}")
print(f"    Token embeddings: {tok_emb_orig.shape}")

# ---- 7. Virtual KD: expression zeroing (per spec) ----
print("\n[7] Virtual KD (expression → 0, rank → 0)...")
gf_scores = {}
gf_percell = {}
gf_gene_ranking = {}

for pg in PG:
    if pg not in gf_genes:
        continue
    pg_idx = gf_genes.index(pg)
    pg_token = gene_token_ids[pg_idx]

    # KD: set expression to 0 → rank becomes 0 (lowest)
    # The gene token stays in the sequence, just at the bottom
    expr_log_kd = expr_log.copy()
    expr_log_kd[:, pg_idx] = 0  # expression → 0

    # Re-rank
    ranked_kd = np.argsort(np.argsort(expr_log_kd, axis=1), axis=1)

    # Build KD input (same gene set, different rank ordering)
    kd_ids, kd_mask = build_input(ranked_kd, gene_token_ids, max_len)

    # Verify target gene is still present
    target_present = np.any(kd_ids == pg_token)
    target_rank_positions = np.argmax(kd_ids == pg_token, axis=1)
    print(f"    {pg}: token={pg_token}, present={target_present}, "
          f"mean_rank_position={target_rank_positions.mean():.0f} "
          f"(should be near end after zeroing)")

    # Encode KD cells
    kd_emb_list = []
    kd_tok_emb_list = []
    with torch.no_grad():
        for i in range(0, nc, bs):
            batch_ids = torch.tensor(kd_ids[i:i+bs]).to(device)
            batch_mask = torch.tensor(kd_mask[i:i+bs]).to(device)
            out = model(input_ids=batch_ids, attention_mask=batch_mask)
            kd_emb_list.append(out.last_hidden_state.mean(dim=1).cpu().numpy())
            kd_tok_emb_list.append(out.last_hidden_state.cpu().numpy())
    kd_emb = np.vstack(kd_emb_list)
    kd_tok_emb = np.concatenate(kd_tok_emb_list, axis=0)

    # (a) Per-cell embedding shift
    cos_sim = np.sum(emb_orig * kd_emb, axis=1) / (
        np.linalg.norm(emb_orig, axis=1) * np.linalg.norm(kd_emb, axis=1) + 1e-10
    )
    cos_dist = 1 - cos_sim
    mean_shift = float(np.mean(cos_dist))
    t_stat, p_val = stats.ttest_1samp(cos_dist, 0)

    gf_scores[pg] = {
        "mean_cosine_dist": mean_shift,
        "std_cosine_dist": float(np.std(cos_dist)),
        "t_statistic": float(t_stat) if np.isfinite(t_stat) else 0,
        "p_value": float(p_val),
    }
    gf_percell[pg] = cos_dist

    # (b) Gene ranking change: compare token embedding shifts
    # For each gene token position, compute embedding shift
    # Map back to gene: in original sort order, which gene is at each position
    orig_sort = np.argsort(expr_ranked[0])[::-1]
    kd_sort = np.argsort(ranked_kd[0])[::-1]

    gene_shifts = []
    for pos in range(min(ng, tok_emb_orig.shape[1] - 1)):
        if pos >= len(orig_sort):
            break
        gene_idx = orig_sort[pos]
        gene_name = gf_genes[gene_idx]
        # Token embedding at this position (skip CLS at position 0)
        tok_pos = pos + 1
        if tok_pos < tok_emb_orig.shape[1] and tok_pos < kd_tok_emb.shape[1]:
            orig_vec = tok_emb_orig[:, tok_pos, :]
            kd_vec = kd_tok_emb[:, tok_pos, :]
            tok_cos_dist = 1 - np.sum(orig_vec * kd_vec, axis=1) / (
                np.linalg.norm(orig_vec, axis=1) * np.linalg.norm(kd_vec, axis=1) + 1e-10
            )
            gene_shifts.append({
                "gene": gene_name,
                "rank_position": pos + 1,
                "kd_rank_position": list(kd_sort).index(gene_idx) + 1 if gene_idx in kd_sort else -1,
                "cosine_shift": float(np.mean(tok_cos_dist)),
            })

    gene_shifts_df = pd.DataFrame(gene_shifts)
    # Sort by cosine shift descending
    gene_shifts_df = gene_shifts_df.sort_values("cosine_shift", ascending=False)
    gf_gene_ranking[pg] = gene_shifts_df

    top_shifted = gene_shifts_df.head(5)
    print(f"    {pg} KD: cos_dist={mean_shift:.6f}, p={p_val:.2e}")
    print(f"      Top shifted genes: {', '.join(top_shifted['gene'].tolist())}")

# ---- 8. Functional state change analysis ----
print("\n[8] Functional state change analysis...")
func_state_changes = {}
for pg in gf_percell:
    cos_dists = gf_percell[pg]
    # Stratify by cell type
    cell_meta_pg = cell_meta.copy()
    cell_meta_pg["cosine_dist"] = cos_dists[:len(cell_meta)]

    ct_means = cell_meta_pg.groupby("celltype")["cosine_dist"].mean().sort_values(ascending=False)
    site_means = cell_meta_pg.groupby("site")["cosine_dist"].mean().sort_values(ascending=False)

    func_state_changes[pg] = {
        "by_celltype": ct_means.to_dict(),
        "by_site": site_means.to_dict(),
    }

    print(f"    {pg} by cell type: {dict(ct_means.round(6))}")
    print(f"    {pg} by site: {dict(site_means.round(6))}")

# ---- 9. Save results ----
print("\n[9] Saving results...")

# Geneformer summary
pd.DataFrame([
    {"gene": g, **{k: v for k, v in s.items() if k != "per_cell_dists"}}
    for g, s in gf_scores.items()
]).to_csv(str(BD / "data" / "block29_geneformer_perturbation.tsv"), sep="\t", index=False)

# Per-cell data
for pg in gf_percell:
    pd.DataFrame({
        "cell_id": cells_gf[:len(gf_percell[pg])],
        "celltype": cell_meta["celltype"].values[:len(gf_percell[pg])],
        "site": cell_meta["site"].values[:len(gf_percell[pg])],
        "cosine_distance": gf_percell[pg],
    }).to_csv(str(BD / "data" / f"block29_geneformer_percell_{pg}.tsv"), sep="\t", index=False)

# Gene ranking changes
for pg in gf_gene_ranking:
    gf_gene_ranking[pg].head(50).to_csv(
        str(BD / "data" / f"block29_geneformer_ranking_change_{pg}.tsv"),
        sep="\t", index=False
    )

# Functional state changes
func_rows = []
for pg in func_state_changes:
    for ct, val in func_state_changes[pg]["by_celltype"].items():
        func_rows.append({"gene": pg, "stratify_by": "celltype", "group": ct,
                          "mean_cosine_dist": val})
    for site, val in func_state_changes[pg]["by_site"].items():
        func_rows.append({"gene": pg, "stratify_by": "site", "group": site,
                          "mean_cosine_dist": val})
pd.DataFrame(func_rows).to_csv(
    str(BD / "data" / "block29_geneformer_functional_state.tsv"), sep="\t", index=False
)

# Summary
with open(str(BD / "summary_geneformer.txt"), "w") as f:
    f.write("method\tGeneformer 316M BERT — Expression-zeroing KD (per spec)\n")
    f.write("tokenization\tOfficial ENSEMBL token dictionary (gc104M)\n")
    f.write(f"n_genes\t{N_GENES_GF}\n")
    f.write(f"n_cells\t{nc}\n")
    f.write("kd_method\texpression → 0, rank → 0 (gene stays in sequence)\n")
    f.write("gene_ranking_comparison\tyes (token embedding shift per gene rank position)\n")
    f.write("functional_state_analysis\tyes (by cell type and site)\n")
    for g in gf_scores:
        s = gf_scores[g]
        f.write(f"gf_{g}_cosine_dist\t{s['mean_cosine_dist']:.6f}\n")
        f.write(f"gf_{g}_p_value\t{s['p_value']:.2e}\n")
        # Top cell type
        if g in func_state_changes:
            top_ct = max(func_state_changes[g]["by_celltype"].items(), key=lambda x: x[1])
            f.write(f"gf_{g}_top_celltype\t{top_ct[0]} ({top_ct[1]:.6f})\n")

print("\n=== Geneformer Corrected Complete ===")
for g in gf_scores:
    s = gf_scores[g]
    print(f"  {g}: Δ={s['mean_cosine_dist']:.6f}, p={s['p_value']:.2e}")
