#!/usr/bin/env python3
"""Convert ieu-b-4953 OpenGWAS VCF into scPagwas GWAS input format."""

from __future__ import annotations

import argparse
import gzip
import math
from pathlib import Path


def first_value(value: str) -> str:
    return value.split(",", 1)[0]


def parse_info_af(info: str) -> str:
    for field in info.split(";"):
        if field.startswith("AF="):
            return first_value(field.split("=", 1)[1])
    return ""


def to_float(value: str) -> float | None:
    if value in {"", "."}:
        return None
    try:
        out = float(first_value(value))
    except ValueError:
        return None
    if not math.isfinite(out):
        return None
    return out


def convert_vcf(vcf_path: Path, out_path: Path) -> tuple[int, int]:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n_seen = 0
    n_written = 0
    with gzip.open(vcf_path, "rt") as source, gzip.open(out_path, "wt") as out:
        out.write("chrom\tpos\trsid\tbeta\tse\tmaf\tp\tlp\n")
        for line in source:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                continue
            n_seen += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            chrom, pos, rsid, _ref, _alt, _qual, _filter, info, fmt, sample = parts[:10]
            keys = fmt.split(":")
            values = sample.split(":")
            sample_map = dict(zip(keys, values))
            beta = to_float(sample_map.get("ES", ""))
            se = to_float(sample_map.get("SE", ""))
            af = to_float(sample_map.get("AF", "") or parse_info_af(info))
            lp = to_float(sample_map.get("LP", ""))
            if beta is None or se is None or se <= 0 or af is None:
                continue
            if rsid == ".":
                rsid = sample_map.get("ID", "")
            if not rsid or rsid == ".":
                rsid = f"{chrom}:{pos}"
            maf = min(af, 1.0 - af)
            p_value = "" if lp is None else f"{10 ** (-lp):.8g}"
            lp_value = "" if lp is None else f"{lp:.8g}"
            out.write(
                f"{chrom}\t{pos}\t{rsid}\t{beta:.8g}\t{se:.8g}\t{maf:.8g}\t{p_value}\t{lp_value}\n"
            )
            n_written += 1
            if n_seen % 1_000_000 == 0:
                print(f"streamed {n_seen:,} VCF rows; wrote {n_written:,}", flush=True)
    return n_seen, n_written


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    n_seen, n_written = convert_vcf(args.vcf, args.out)
    print(f"done: seen={n_seen:,}; written={n_written:,}; output={args.out}", flush=True)


if __name__ == "__main__":
    main()
