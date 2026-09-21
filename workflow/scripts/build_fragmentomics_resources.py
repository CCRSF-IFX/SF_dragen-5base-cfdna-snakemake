#!/usr/bin/env python3
"""Build small deterministic GRCh38 resources from a FASTA index and GENCODE GTF."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path


PRIMARY_CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


def parse_fai(path: Path) -> dict[str, int]:
    contigs: dict[str, int] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            contigs[fields[0]] = int(fields[1])
    missing = sorted(set(PRIMARY_CONTIGS) - set(contigs))
    if missing:
        raise ValueError(f"FASTA index lacks required GRCh38 contigs: {missing}")
    return contigs


def parse_attributes(text: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for item in text.rstrip(";").split("; "):
        if " " not in item:
            continue
        key, value = item.split(" ", 1)
        attributes[key] = value.strip('"')
    return attributes


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta-fai", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--delfi-bin-size", type=int, default=100_000)
    args = parser.parse_args()

    if args.delfi_bin_size <= 0:
        raise ValueError("DELFI bin size must be positive")
    lengths = parse_fai(Path(args.fasta_fai))
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    chrom_sizes = output_dir / "grch38.primary.chrom.sizes"
    autosome_sizes = output_dir / "grch38.autosomes.chrom.sizes"
    delfi_bins = output_dir / "grch38.autosomes.100kb.bed"
    tss_bed = output_dir / "gencode.v29.primary_gene_tss.bed"

    chrom_sizes.write_text(
        "".join(f"{contig}\t{lengths[contig]}\n" for contig in PRIMARY_CONTIGS),
        encoding="utf-8",
    )
    autosome_sizes.write_text(
        "".join(f"{contig}\t{lengths[contig]}\n" for contig in AUTOSOMES),
        encoding="utf-8",
    )
    with delfi_bins.open("w", encoding="utf-8") as handle:
        for contig in AUTOSOMES:
            for start in range(0, lengths[contig], args.delfi_bin_size):
                stop = min(start + args.delfi_bin_size, lengths[contig])
                handle.write(f"{contig}\t{start}\t{stop}\n")

    tss_rows: list[tuple[int, int, int, str, str]] = []
    contig_order = {contig: index for index, contig in enumerate(PRIMARY_CONTIGS)}
    with open_text(Path(args.gtf)) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene" or fields[0] not in contig_order:
                continue
            start, end = int(fields[3]), int(fields[4])
            strand = fields[6]
            tss = start - 1 if strand == "+" else end - 1
            attributes = parse_attributes(fields[8])
            gene_id = attributes.get("gene_id", "unknown")
            gene_name = attributes.get("gene_name", gene_id)
            name = f"{gene_name}|{gene_id}"
            tss_rows.append((contig_order[fields[0]], tss, tss + 1, name, strand))
    tss_rows.sort(key=lambda row: (row[0], row[1], row[2], row[3], row[4]))
    with tss_bed.open("w", encoding="utf-8") as handle:
        for contig_index, start, stop, name, strand in tss_rows:
            handle.write(f"{PRIMARY_CONTIGS[contig_index]}\t{start}\t{stop}\t{name}\t0\t{strand}\n")

    print(f"primary_contigs={len(PRIMARY_CONTIGS)}")
    print(f"autosomal_bins={sum((lengths[c] + args.delfi_bin_size - 1) // args.delfi_bin_size for c in AUTOSOMES)}")
    print(f"gene_tss={len(tss_rows)}")


if __name__ == "__main__":
    main()
