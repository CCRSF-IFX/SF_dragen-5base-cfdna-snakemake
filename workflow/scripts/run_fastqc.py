#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Run FastQC on one sample without copying FASTQs")
    parser.add_argument("--fastq-list", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--fastqc", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--kmers", type=int, required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--output-manifest", required=True)
    args = parser.parse_args()

    with open(args.fastq_list, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or {row["RGSM"] for row in rows} != {args.sample}:
        raise ValueError("per-sample FASTQ list is empty or contains another sample")
    fastqs = [Path(row[key]) for row in rows for key in ("Read1File", "Read2File")]
    if len({path.name for path in fastqs}) != len(fastqs):
        raise ValueError("FASTQ basenames must be unique for deterministic FastQC outputs")
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [args.fastqc, "--outdir", str(output_dir), "--noextract", "--kmers", str(args.kmers),
         "--threads", str(args.threads), "--format", "fastq", *map(str, fastqs)],
        check=True,
    )
    manifest = Path(args.output_manifest)
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "fastq", "html", "zip"])
        for fastq in fastqs:
            stem = fastq.name
            for suffix in (".gz", ".bz2", ".fastq", ".fq"):
                if stem.endswith(suffix):
                    stem = stem[: -len(suffix)]
            html = output_dir / f"{stem}_fastqc.html"
            archive = output_dir / f"{stem}_fastqc.zip"
            if not html.is_file() or not archive.is_file():
                raise FileNotFoundError(f"FastQC did not create expected outputs for {fastq}")
            writer.writerow([args.sample, fastq, html, archive])


if __name__ == "__main__":
    main()
