#!/usr/bin/env python3
"""Perform bounded validation of a coordinate-sorted, indexed GRCh38 BAM."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
from datetime import datetime, timezone
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", required=True)
    parser.add_argument("--bai", required=True)
    parser.add_argument("--chrom-sizes", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def run_checked(command: list[str]) -> str:
    result = subprocess.run(command, check=False, capture_output=True, text=True)
    if result.returncode != 0:
        detail = result.stderr.strip() or result.stdout.strip()
        raise RuntimeError(f"Command failed ({' '.join(command)}): {detail}")
    return result.stdout


def read_expected_contigs(path: Path) -> dict[str, int]:
    contigs: dict[str, int] = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 2:
                raise ValueError(f"{path}:{line_number}: expected two columns")
            contigs[fields[0]] = int(fields[1])
    return contigs


def parse_header(text: str) -> tuple[str | None, dict[str, int], set[str]]:
    sort_order = None
    contigs: dict[str, int] = {}
    samples: set[str] = set()
    for line in text.splitlines():
        fields = line.split("\t")
        if fields[0] == "@HD":
            values = dict(field.split(":", 1) for field in fields[1:] if ":" in field)
            sort_order = values.get("SO")
        elif fields[0] == "@SQ":
            values = dict(field.split(":", 1) for field in fields[1:] if ":" in field)
            if "SN" in values and "LN" in values:
                contigs[values["SN"]] = int(values["LN"])
        elif fields[0] == "@RG":
            values = dict(field.split(":", 1) for field in fields[1:] if ":" in field)
            if values.get("SM"):
                samples.add(values["SM"])
    return sort_order, contigs, samples


def main() -> None:
    args = parse_args()
    bam = Path(args.bam).resolve()
    bai = Path(args.bai).resolve()
    chrom_sizes = Path(args.chrom_sizes).resolve()
    for label, path in (("BAM", bam), ("BAI", bai), ("chromosome sizes", chrom_sizes)):
        if not path.is_file():
            raise FileNotFoundError(f"{label} file does not exist: {path}")
        if not os.access(path, os.R_OK):
            raise PermissionError(f"{label} file is not readable: {path}")

    recognized_indexes = {
        Path(str(bam) + ".bai").resolve(),
        bam.with_suffix(".bai").resolve(),
    }
    if bai not in recognized_indexes:
        raise ValueError(
            "BAI path must follow a samtools/pysam-discoverable convention "
            f"for {bam}; got {bai}"
        )

    run_checked([args.samtools, "quickcheck", "-v", str(bam)])
    index_stats = run_checked([args.samtools, "idxstats", str(bam)])
    if not index_stats.strip():
        raise ValueError(f"BAM index produced no contig statistics: {bai}")
    header = run_checked([args.samtools, "view", "-H", str(bam)])
    sort_order, observed_contigs, read_group_samples = parse_header(header)
    if sort_order != "coordinate":
        raise ValueError(f"BAM must be coordinate sorted; header SO is {sort_order!r}")

    expected_contigs = read_expected_contigs(chrom_sizes)
    mismatches = {
        contig: {"expected": length, "observed": observed_contigs.get(contig)}
        for contig, length in expected_contigs.items()
        if observed_contigs.get(contig) != length
    }
    if mismatches:
        preview = list(mismatches.items())[:5]
        raise ValueError(f"BAM header is incompatible with configured GRCh38 contigs: {preview}")
    if read_group_samples and args.sample not in read_group_samples:
        raise ValueError(
            f"Expected sample {args.sample!r} is absent from BAM @RG SM values: "
            f"{sorted(read_group_samples)}"
        )

    bam_stat = bam.stat()
    bai_stat = bai.stat()
    report = {
        "sample": args.sample,
        "status": "PASS",
        "validated_at": datetime.now(timezone.utc).isoformat(),
        "checks": {
            "samtools_quickcheck": "PASS",
            "samtools_idxstats": "PASS",
            "sort_order": sort_order,
            "grch38_contig_lengths": "PASS",
            "read_group_sample": "PASS" if read_group_samples else "NOT_DECLARED",
        },
        "bam": {
            "path": str(bam),
            "size_bytes": bam_stat.st_size,
            "mtime": datetime.fromtimestamp(bam_stat.st_mtime, timezone.utc).isoformat(),
        },
        "bai": {
            "path": str(bai),
            "size_bytes": bai_stat.st_size,
            "mtime": datetime.fromtimestamp(bai_stat.st_mtime, timezone.utc).isoformat(),
        },
        "read_group_samples": sorted(read_group_samples),
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
