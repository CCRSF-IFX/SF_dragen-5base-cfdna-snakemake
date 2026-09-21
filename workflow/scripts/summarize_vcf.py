#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


def summarize(path: str) -> dict[str, int]:
    counts = {"pass_records": 0, "snv_records": 0, "indel_records": 0, "multiallelic_records": 0}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                raise ValueError("Malformed VCF record")
            counts["pass_records"] += 1
            ref, alts = fields[3], fields[4].split(",")
            if len(alts) > 1:
                counts["multiallelic_records"] += 1
            if all(len(ref) == len(alt) == 1 for alt in alts):
                counts["snv_records"] += 1
            else:
                counts["indel_records"] += 1
    return counts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    definitions = {
        "pass_records": "Records retained by bcftools view -f PASS.",
        "snv_records": "PASS records whose REF and every ALT are single nucleotides.",
        "indel_records": "PASS records not classified as SNV records.",
        "multiallelic_records": "PASS records with more than one ALT allele.",
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "metric", "value", "definition"])
        for metric, value in summarize(args.vcf).items():
            writer.writerow([args.sample, metric, value, definitions[metric]])


if __name__ == "__main__":
    main()
