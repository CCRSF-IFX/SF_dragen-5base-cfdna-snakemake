from __future__ import annotations

import argparse
import csv
import gzip
import math
from pathlib import Path


DEFINITIONS = {
    "total_usable_fragments": ("count", "Sum of counts in the retained 1-bp histogram."),
    "mean_fragment_length_bp": ("bp", "Count-weighted arithmetic mean fragment length."),
    "median_fragment_length_bp": ("bp", "50th percentile using linear interpolation of the empirical distribution."),
    "mode_fragment_length_bp": ("bp", "Length with the largest count; smallest length wins ties."),
    "fragment_length_sd_bp": ("bp", "Population standard deviation of fragment lengths."),
    "fragment_length_q1_bp": ("bp", "25th percentile using linear interpolation of the empirical distribution."),
    "fragment_length_q3_bp": ("bp", "75th percentile using linear interpolation of the empirical distribution."),
    "fragment_length_iqr_bp": ("bp", "Q3 minus Q1."),
    "fraction_lt_100bp": ("fraction", "Fraction of fragments with length strictly below 100 bp."),
    "fraction_lt_120bp": ("fraction", "Fraction of fragments with length strictly below 120 bp."),
    "fraction_lt_150bp": ("fraction", "Fraction of fragments with length strictly below 150 bp."),
    "fraction_90_150bp": ("fraction", "Fraction of fragments 90-150 bp inclusive."),
    "fraction_151_220bp": ("fraction", "Fraction of fragments 151-220 bp inclusive."),
    "short_long_ratio_90_150_over_151_220": ("ratio", "Count at 90-150 bp divided by count at 151-220 bp."),
    "dominant_mono_nucleosome_peak_bp": ("bp", "Most frequent length in the predefined 120-220 bp mono-nucleosome search interval; smallest length wins ties."),
}


def _open_text(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def read_histogram(path: str | Path) -> dict[int, int]:
    counts: dict[int, int] = {}
    with _open_text(path) as handle:
        rows = (line for line in handle if line.strip() and not line.startswith("#"))
        reader = csv.DictReader(rows, delimiter="\t")
        if reader.fieldnames != ["min", "max", "count"]:
            raise ValueError("fragment histogram must have columns: min, max, count")
        for row in reader:
            lower, upper, count = int(row["min"]), int(row["max"]), int(row["count"])
            if lower != upper:
                raise ValueError("summary requires a full 1-bp fragment histogram")
            if count < 0 or lower in counts:
                raise ValueError("fragment histogram has negative or duplicate counts")
            counts[lower] = count
    if not counts or sum(counts.values()) == 0:
        raise ValueError("fragment histogram contains no usable fragments")
    return counts


def _order_statistic(counts: dict[int, int], rank: int) -> float:
    cumulative = 0
    for length in sorted(counts):
        cumulative += counts[length]
        if rank < cumulative:
            return float(length)
    raise IndexError("fragment-length rank exceeds total count")


def weighted_quantile(counts: dict[int, int], probability: float) -> float:
    total = sum(counts.values())
    position = (total - 1) * probability
    lower_rank = math.floor(position)
    upper_rank = math.ceil(position)
    fraction = position - lower_rank
    lower = _order_statistic(counts, lower_rank)
    upper = _order_statistic(counts, upper_rank)
    return lower + fraction * (upper - lower)


def summarize(counts: dict[int, int]) -> dict[str, int | float]:
    total = sum(counts.values())
    mean = sum(length * count for length, count in counts.items()) / total
    variance = sum(count * (length - mean) ** 2 for length, count in counts.items()) / total
    q1 = weighted_quantile(counts, 0.25)
    median = weighted_quantile(counts, 0.5)
    q3 = weighted_quantile(counts, 0.75)
    mode = min(length for length, count in counts.items() if count == max(counts.values()))

    def count_where(predicate):
        return sum(count for length, count in counts.items() if predicate(length))

    short = count_where(lambda length: 90 <= length <= 150)
    long = count_where(lambda length: 151 <= length <= 220)
    mono = {length: count for length, count in counts.items() if 120 <= length <= 220}
    mono_peak = (
        min(length for length, count in mono.items() if count == max(mono.values()))
        if mono and max(mono.values()) > 0
        else math.nan
    )
    return {
        "total_usable_fragments": total,
        "mean_fragment_length_bp": mean,
        "median_fragment_length_bp": median,
        "mode_fragment_length_bp": mode,
        "fragment_length_sd_bp": variance**0.5,
        "fragment_length_q1_bp": q1,
        "fragment_length_q3_bp": q3,
        "fragment_length_iqr_bp": q3 - q1,
        "fraction_lt_100bp": count_where(lambda length: length < 100) / total,
        "fraction_lt_120bp": count_where(lambda length: length < 120) / total,
        "fraction_lt_150bp": count_where(lambda length: length < 150) / total,
        "fraction_90_150bp": short / total,
        "fraction_151_220bp": long / total,
        "short_long_ratio_90_150_over_151_220": short / long if long else math.nan,
        "dominant_mono_nucleosome_peak_bp": mono_peak,
    }


def write_summary(metrics: dict[str, int | float], output: str | Path) -> None:
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value", "unit", "definition"])
        for metric, value in metrics.items():
            unit, definition = DEFINITIONS[metric]
            writer.writerow([metric, value, unit, definition])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--histogram", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    write_summary(summarize(read_histogram(args.histogram)), args.output)


if __name__ == "__main__":
    main()
