from __future__ import annotations

import argparse
import csv
import itertools
import math
from pathlib import Path


DEFINITIONS = {
    "motif_diversity_score": ("score", "FinaleToolkit 1.1.0 MDS: normalized Shannon entropy over all 4-mer frequencies."),
    "top_end_motif": ("4mer", "Lexicographically first 4-mer among those with the largest frequency."),
    "top_end_motif_frequency": ("fraction", "Frequency of the reported top 4-mer."),
    "ccca_end_motif_frequency": ("fraction", "Frequency of the CCCA 5-prime end motif."),
}


def read_motifs(path: str | Path) -> dict[str, float]:
    motifs: dict[str, float] = {}
    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) != 2:
                raise ValueError("end-motif table must have exactly two columns")
            motif, frequency_text = row
            if motif in motifs:
                raise ValueError(f"duplicate motif: {motif}")
            motifs[motif] = float(frequency_text)
    expected = {"".join(kmer) for kmer in itertools.product("ACGT", repeat=4)}
    if set(motifs) != expected:
        raise ValueError("end-motif table must contain each of the 256 DNA 4-mers once")
    if any(not math.isfinite(value) or value < 0 for value in motifs.values()):
        raise ValueError("end-motif frequencies must be finite and non-negative")
    return motifs


def summarize_motifs(motifs: dict[str, float], mds: float) -> dict[str, str | float]:
    if not math.isfinite(mds):
        raise ValueError("motif diversity score must be finite")
    top_frequency = max(motifs.values())
    top_motif = min(motif for motif, value in motifs.items() if value == top_frequency)
    return {
        "motif_diversity_score": mds,
        "top_end_motif": top_motif,
        "top_end_motif_frequency": top_frequency,
        "ccca_end_motif_frequency": motifs["CCCA"],
    }


def write_summary(metrics: dict[str, str | float], output: str | Path) -> None:
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value", "unit", "definition"])
        for metric, value in metrics.items():
            unit, definition = DEFINITIONS[metric]
            writer.writerow([metric, value, unit, definition])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--motifs", required=True)
    parser.add_argument("--mds", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    mds = float(Path(args.mds).read_text().strip())
    write_summary(summarize_motifs(read_motifs(args.motifs), mds), args.output)


if __name__ == "__main__":
    main()
