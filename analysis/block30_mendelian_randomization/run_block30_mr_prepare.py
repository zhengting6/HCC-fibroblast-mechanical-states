#!/usr/bin/env python3
"""Prepare Block30 specified-method MR inputs.

This script does not run a proxy survival analysis. It prepares real two-sample
MR input files for the companion R script:

1. exposure: eQTLGen Phase I blood cis-eQTLs queried from the official
   MOLGENIS API for the Block15 prognostic genes, using P < 5e-8;
2. outcome: local IEU OpenGWAS HCC dataset ieu-b-4953 VCF;
3. IV filtering: outcome MAF > 1%, exposure F > 10, and LD pruning with
   Ensembl 1000G EUR LD API at r2 >= 0.001 where available.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests


def find_project_root() -> Path:
    for start in [Path(__file__).resolve(), Path.cwd().resolve()]:
        base = start if start.is_dir() else start.parent
        for path in [base, *base.parents]:
            if (path / "analysis").is_dir() and (path / "data").is_dir():
                return path
    raise FileNotFoundError("Could not locate project root.")


ROOT = find_project_root()
BD = ROOT / "results" / "block30_mendelian_randomization"
DATA_DIR = BD / "data"
LD_CACHE = DATA_DIR / "ensembl_ld_cache"
for directory in (DATA_DIR, LD_CACHE):
    directory.mkdir(parents=True, exist_ok=True)

GENE_FILE = ROOT / "results" / "block15_101_machine_learning" / "data" / "block15_final_model_features.tsv"
OUTCOME_VCF = ROOT / "data" / "gwas" / "ieu-b-4953.vcf.gz"
EQTLGEN_API = "https://eqtlgen.molgeniscloud.org/api/v2/eqtlgen_v2_cis_eqtl"
EQTLGEN_DOWNLOAD = (
    "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
    "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
)
ENSEMBL_LD_API = "https://rest.ensembl.org/ld/human/{snp}/1000GENOMES:phase_3:EUR"
LOCAL_LD_DIR = ROOT / "resources" / "ld_reference"
LOCAL_TOOL_DIR = ROOT / "resources" / "tools"

EXPOSURE_ALL = DATA_DIR / "block30_eqtlgen_api_exposures_p5e-8.tsv"
OUTCOME_ALL = DATA_DIR / "block30_outcome_snps_from_ieu_b_4953_all_exposure_snps.tsv"
EXPOSURE_CLUMPED = DATA_DIR / "block30_exposure_iv_after_ld_clump.tsv"
OUTCOME_CLUMPED = DATA_DIR / "block30_outcome_iv_from_ieu_b_4953.tsv"
INSTRUMENT_SUMMARY = DATA_DIR / "block30_instrument_summary.tsv"
LD_LOG = DATA_DIR / "block30_ld_clump_log.tsv"


def request_json(url: str, params: dict[str, Any] | None = None, retries: int = 4) -> dict[str, Any] | list[Any]:
    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            response = requests.get(
                url,
                params=params,
                headers={"Content-Type": "application/json"},
                timeout=90,
            )
            response.raise_for_status()
            return response.json()
        except Exception as exc:  # noqa: BLE001 - retain original error for retry context
            last_error = exc
            time.sleep(2 + attempt * 3)
    raise RuntimeError(f"Failed request after {retries} attempts: {url}") from last_error


def load_final_genes() -> list[str]:
    genes = pd.read_csv(GENE_FILE, sep="\t")["gene_symbol"].dropna().astype(str).tolist()
    if not genes:
        raise RuntimeError(f"No Block15 final genes found in {GENE_FILE}")
    return genes


def query_eqtlgen_gene(gene: str, p_threshold: float = 5e-8) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    start = 0
    page_size = 10_000
    attrs = "pvalue,gene(*),SNP(*),zscore,FDR,nr_samples,nr_cohorts,assessed_allele,other_allele"
    query = f"gene.Symbol=={gene};pvalue=lt={p_threshold}"

    while True:
        payload = request_json(
            EQTLGEN_API,
            params={
                "num": page_size,
                "start": start,
                "sort": "pvalue:asc",
                "attrs": attrs,
                "q": query,
            },
        )
        if not isinstance(payload, dict):
            raise RuntimeError(f"Unexpected eQTLGen response for {gene}: {type(payload)}")
        items = payload.get("items", [])
        for item in items:
            rows.append(
                {
                    "SNP": item["SNP"]["ID"],
                    "SNPChr": item["SNP"]["Chr"],
                    "SNPPos": item["SNP"]["Pos"],
                    "Gene": item["gene"]["ID"],
                    "GeneSymbol": item["gene"]["Symbol"],
                    "GeneChr": item["gene"]["Chr"],
                    "GenePos": item["gene"]["Pos"],
                    "Pvalue": item["pvalue"],
                    "Zscore": item["zscore"],
                    "AssessedAllele": item["assessed_allele"],
                    "OtherAllele": item["other_allele"],
                    "NrCohorts": item["nr_cohorts"],
                    "NrSamples": item["nr_samples"],
                    "FDR": item.get("FDR"),
                }
            )
        total = int(payload.get("total", len(rows)))
        if not items or start + page_size >= total:
            break
        start += page_size

    return pd.DataFrame(rows)


def collect_eqtlgen_exposures(genes: list[str], refresh: bool = False) -> pd.DataFrame:
    if EXPOSURE_ALL.exists() and not refresh:
        exposure = pd.read_csv(EXPOSURE_ALL, sep="\t")
        if set(exposure["GeneSymbol"]).issubset(set(genes)):
            return exposure

    frames = []
    for gene in genes:
        print(f"Querying eQTLGen API for {gene} P<5e-8", flush=True)
        frame = query_eqtlgen_gene(gene)
        print(f"  {gene}: {len(frame)} IV candidates", flush=True)
        if not frame.empty:
            frames.append(frame)
    exposure = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    exposure.to_csv(EXPOSURE_ALL, sep="\t", index=False)
    return exposure


def parse_float(value: str | None) -> float:
    if value is None or value == "":
        return math.nan
    try:
        return float(value.split(",")[0])
    except ValueError:
        return math.nan


def extract_outcome(snps: set[str], refresh: bool = False) -> pd.DataFrame:
    if OUTCOME_ALL.exists() and not refresh:
        outcome = pd.read_csv(OUTCOME_ALL, sep="\t")
        if snps.issubset(set(outcome["SNP"].astype(str))):
            return outcome

    rows: list[dict[str, Any]] = []
    with gzip.open(OUTCOME_VCF, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            snp = parts[2]
            if snp not in snps:
                continue
            fmt = parts[8].split(":")
            vals = parts[9].split(":")
            values = dict(zip(fmt, vals, strict=False))
            lp = parse_float(values.get("LP"))
            rows.append(
                {
                    "SNP": snp,
                    "out_chr": parts[0],
                    "out_pos": int(parts[1]),
                    "other_allele.outcome": parts[3],
                    "effect_allele.outcome": parts[4].split(",")[0],
                    "beta.outcome": parse_float(values.get("ES")),
                    "se.outcome": parse_float(values.get("SE")),
                    "pval.outcome": 10 ** (-lp) if math.isfinite(lp) else math.nan,
                    "eaf.outcome": parse_float(values.get("AF")),
                    "samplesize.outcome": 372_184,
                    "ncase.outcome": 168,
                    "ncontrol.outcome": 372_016,
                    "outcome": "HCC risk (ieu-b-4953)",
                    "id.outcome": "ieu-b-4953",
                }
            )
    outcome = pd.DataFrame(rows)
    outcome.to_csv(OUTCOME_ALL, sep="\t", index=False)
    return outcome


def get_ld_neighbors(snp: str, r2: float = 0.001, window_kb: int = 500) -> set[str]:
    cache_file = LD_CACHE / f"{snp}.json"
    if cache_file.exists():
        payload = json.loads(cache_file.read_text())
    else:
        url = ENSEMBL_LD_API.format(snp=snp)
        payload = request_json(url, params={"r2": str(r2), "window_size": str(window_kb)}, retries=3)
        cache_file.write_text(json.dumps(payload), encoding="utf-8")

    neighbors = {snp}
    if isinstance(payload, list):
        for pair in payload:
            neighbors.add(str(pair.get("variation1")))
            neighbors.add(str(pair.get("variation2")))
    return neighbors


def find_local_ld_resources() -> tuple[Path | None, Path | None]:
    """Find local PLINK and 1000G EUR reference files if they already exist."""
    plink_candidates = [
        LOCAL_TOOL_DIR / "plink19" / "plink",
        Path(shutil.which("plink") or ""),
        Path(shutil.which("plink2") or ""),
    ]
    plink = next((p for p in plink_candidates if str(p) and p.exists() and os.access(p, os.X_OK)), None)

    bfile_candidates = [
        LOCAL_LD_DIR / "1kg.v3" / "EUR",
        LOCAL_LD_DIR / "EUR",
    ]
    bfile = next(
        (
            prefix
            for prefix in bfile_candidates
            if prefix.with_suffix(".bed").exists()
            and prefix.with_suffix(".bim").exists()
            and prefix.with_suffix(".fam").exists()
        ),
        None,
    )
    return plink, bfile


def local_plink_ld_clump(
    candidates: pd.DataFrame,
    genes: list[str],
    plink: Path,
    bfile: Path,
    r2: float = 0.001,
    window_kb: int = 10_000,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    kept_rows = []
    log_rows = []
    with tempfile.TemporaryDirectory(prefix="block30_plink_clump_") as tmp:
        tmpdir = Path(tmp)
        for gene in genes:
            gdf = candidates[candidates["GeneSymbol"] == gene].sort_values("Pvalue").copy()
            if gdf.empty:
                log_rows.append(
                    {
                        "gene": gene,
                        "lead_snp": "",
                        "lead_p": math.nan,
                        "ld_neighbors_returned": 0,
                        "status": "no_candidates",
                        "error": "",
                    }
                )
                continue
            clump_input = tmpdir / f"{gene}.clump_input"
            out_prefix = tmpdir / f"{gene}.plink"
            gdf[["SNP", "Pvalue"]].rename(columns={"Pvalue": "P"}).to_csv(
                clump_input,
                sep="\t",
                index=False,
            )
            cmd = [
                str(plink),
                "--bfile",
                str(bfile),
                "--clump",
                str(clump_input),
                "--clump-p1",
                "5e-8",
                "--clump-p2",
                "1",
                "--clump-r2",
                str(r2),
                "--clump-kb",
                str(window_kb),
                "--out",
                str(out_prefix),
            ]
            completed = subprocess.run(cmd, text=True, capture_output=True, check=False)
            clumped_file = out_prefix.with_suffix(".clumped")
            if not clumped_file.exists():
                raise RuntimeError(
                    f"PLINK clump failed for {gene}: {completed.stderr or completed.stdout}"
                )
            if completed.returncode != 0:
                msg = completed.stderr or completed.stdout or ""
                warnings.warn(f"PLINK clump for {gene} returned non-zero (missing SNPs in reference): {msg[:200]}")
            clumped = pd.read_csv(clumped_file, sep=r"\s+", engine="python")
            kept_snps = set(clumped["SNP"].astype(str)) if "SNP" in clumped.columns else set()
            kept_rows.extend(gdf[gdf["SNP"].astype(str).isin(kept_snps)].to_dict("records"))
            for _, row in clumped.iterrows():
                log_rows.append(
                    {
                        "gene": gene,
                        "lead_snp": row.get("SNP", ""),
                        "lead_p": row.get("P", math.nan),
                        "ld_neighbors_returned": row.get("SP2", "NONE"),
                        "status": "plink_1kg_eur_10mb",
                        "error": "",
                    }
                )
            print(f"PLINK LD clump {gene}: {len(gdf)} candidates -> {len(kept_snps)} IVs", flush=True)
    return pd.DataFrame(kept_rows), pd.DataFrame(log_rows)


def ensembl_ld_clump(candidates: pd.DataFrame, genes: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    kept_rows = []
    log_rows = []
    for gene in genes:
        gdf = candidates[candidates["GeneSymbol"] == gene].sort_values("Pvalue")
        removed: set[str] = set()
        kept = 0
        for _, row in gdf.iterrows():
            snp = str(row["SNP"])
            if snp in removed:
                continue
            kept_rows.append(row)
            kept += 1
            try:
                neighbors = get_ld_neighbors(snp)
                status = "ok"
                error = ""
            except Exception as exc:  # noqa: BLE001 - LD endpoint can miss variants
                neighbors = {snp}
                status = "failed_keep_lead"
                error = str(exc)
            removed.update(neighbors)
            log_rows.append(
                {
                    "gene": gene,
                    "lead_snp": snp,
                    "lead_p": row["Pvalue"],
                    "ld_neighbors_returned": len(neighbors),
                    "status": status,
                    "error": error,
                }
            )
        print(f"LD clump {gene}: {len(gdf)} outcome-matched candidates -> {kept} IVs", flush=True)

    clumped = pd.DataFrame(kept_rows)
    log = pd.DataFrame(log_rows)
    return clumped, log


def build_twosamplemr_inputs(refresh: bool = False) -> None:
    genes = load_final_genes()
    exposure = collect_eqtlgen_exposures(genes, refresh=refresh)
    if exposure.empty:
        raise RuntimeError("No eQTLGen P<5e-8 exposure variants were returned for Block15 genes.")

    outcome = extract_outcome(set(exposure["SNP"].astype(str)), refresh=refresh)
    merged = exposure.merge(outcome, on="SNP", how="inner")
    merged["maf.outcome"] = merged["eaf.outcome"].apply(lambda x: min(x, 1 - x) if pd.notna(x) else math.nan)
    merged["NrSamples"] = pd.to_numeric(merged["NrSamples"], errors="coerce")
    merged["Zscore"] = pd.to_numeric(merged["Zscore"], errors="coerce")
    merged["beta.exposure"] = merged["Zscore"] / merged["NrSamples"].pow(0.5)
    merged["se.exposure"] = 1.0 / merged["NrSamples"].pow(0.5)
    merged["F_statistic"] = (merged["beta.exposure"] / merged["se.exposure"]).pow(2)

    candidates = merged[
        (merged["Pvalue"] < 5e-8)
        & (merged["F_statistic"] > 10)
        & (merged["maf.outcome"].isna() | (merged["maf.outcome"] > 0.01))
    ].copy()
    if candidates.empty:
        raise RuntimeError("No instruments remained after outcome match, F>10, and MAF>1% filters.")

    plink, bfile = find_local_ld_resources()
    if plink is not None and bfile is not None:
        clumped, ld_log = local_plink_ld_clump(candidates, genes, plink=plink, bfile=bfile)
        ld_source = f"PLINK local 1000G EUR ({bfile})"
        ld_window_kb = 10_000
    else:
        print(
            "Local PLINK/1000G EUR reference not complete; falling back to Ensembl REST 500kb LD.",
            flush=True,
        )
        clumped, ld_log = ensembl_ld_clump(candidates, genes)
        ld_source = "Ensembl REST 1000GENOMES:phase_3:EUR"
        ld_window_kb = 500
    if clumped.empty:
        raise RuntimeError("No instruments remained after LD clumping.")

    clumped["effect_allele.exposure"] = clumped["AssessedAllele"]
    clumped["other_allele.exposure"] = clumped["OtherAllele"]
    clumped["eaf.exposure"] = pd.NA
    clumped["pval.exposure"] = clumped["Pvalue"]
    clumped["samplesize.exposure"] = clumped["NrSamples"]
    clumped["exposure"] = clumped["GeneSymbol"] + " expression (eQTLGen blood cis-eQTL)"
    clumped["id.exposure"] = clumped["GeneSymbol"]
    clumped["ld_clump_source"] = ld_source
    clumped["ld_clump_r2"] = 0.001
    clumped["ld_clump_window_kb"] = ld_window_kb

    exposure_cols = [
        "SNP",
        "beta.exposure",
        "se.exposure",
        "effect_allele.exposure",
        "other_allele.exposure",
        "eaf.exposure",
        "pval.exposure",
        "samplesize.exposure",
        "exposure",
        "id.exposure",
        "GeneSymbol",
        "Gene",
        "SNPChr",
        "SNPPos",
        "GeneChr",
        "GenePos",
        "Zscore",
        "F_statistic",
        "FDR",
        "ld_clump_source",
        "ld_clump_r2",
        "ld_clump_window_kb",
    ]
    clumped[exposure_cols].to_csv(EXPOSURE_CLUMPED, sep="\t", index=False)

    outcome_cols = [
        "SNP",
        "beta.outcome",
        "se.outcome",
        "effect_allele.outcome",
        "other_allele.outcome",
        "eaf.outcome",
        "pval.outcome",
        "samplesize.outcome",
        "ncase.outcome",
        "ncontrol.outcome",
        "outcome",
        "id.outcome",
        "out_chr",
        "out_pos",
    ]
    clumped[outcome_cols].to_csv(OUTCOME_CLUMPED, sep="\t", index=False)
    ld_log.to_csv(LD_LOG, sep="\t", index=False)

    summary_rows = []
    for gene in genes:
        summary_rows.append(
            {
                "gene": gene,
                "eqtlgen_p5e8": int((exposure["GeneSymbol"] == gene).sum()),
                "outcome_matched": int((merged["GeneSymbol"] == gene).sum()),
                "after_f_maf_filters": int((candidates["GeneSymbol"] == gene).sum()),
                "after_ld_clump": int((clumped["GeneSymbol"] == gene).sum()),
                "after_ensembl_ld_clump": int((clumped["GeneSymbol"] == gene).sum()),
            }
        )
    pd.DataFrame(summary_rows).to_csv(INSTRUMENT_SUMMARY, sep="\t", index=False)

    print(f"Wrote {EXPOSURE_CLUMPED}")
    print(f"Wrote {OUTCOME_CLUMPED}")
    print(f"eQTLGen API source: {EQTLGEN_API}")
    print(f"eQTLGen bulk download reference: {EQTLGEN_DOWNLOAD}")
    print(f"Outcome source: {OUTCOME_VCF}")


def main() -> None:
    refresh = os.environ.get("BLOCK30_REFRESH_API", "0") == "1"
    if EXPOSURE_CLUMPED.exists() and OUTCOME_CLUMPED.exists() and not refresh:
        print("Prepared MR input files already exist; set BLOCK30_REFRESH_API=1 to refresh.")
        print(f"Using {EXPOSURE_CLUMPED}")
        print(f"Using {OUTCOME_CLUMPED}")
        return
    build_twosamplemr_inputs(refresh=refresh)


if __name__ == "__main__":
    main()
