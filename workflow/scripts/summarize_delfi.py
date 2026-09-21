from __future__ import annotations

import argparse
import csv
import gzip
import math
import statistics
from pathlib import Path


DEFINITIONS = {
    "delfi_mean_short_long_ratio": ("ratio", "Arithmetic mean of usable regional GC-corrected short/long ratios."),
    "delfi_median_short_long_ratio": ("ratio", "Median of usable regional GC-corrected short/long ratios."),
    "delfi_ratio_sd": ("ratio", "Population standard deviation of usable regional ratios."),
    "delfi_ratio_q1": ("ratio", "25th percentile of usable regional ratios using linear interpolation."),
    "delfi_ratio_q3": ("ratio", "75th percentile of usable regional ratios using linear interpolation."),
    "delfi_ratio_iqr": ("ratio", "Regional ratio Q3 minus Q1."),
    "delfi_total_fragments_represented": ("count", "Sum of raw num_frags over output regions."),
    "delfi_usable_windows": ("count", "Output regions with a finite selected ratio and num_frags greater than zero."),
    "delfi_total_windows": ("count", "All regional rows retained in the DELFI output."),
    "delfi_fraction_usable_windows": ("fraction", "Usable regional rows divided by all retained regional rows."),
}


def _open_text(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def _quantile(values: list[float], probability: float) -> float:
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    fraction = position - lower
    return ordered[lower] + fraction * (ordered[upper] - ordered[lower])


def summarize_delfi(path: str | Path) -> dict[str, int | float]:
    with _open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("DELFI output is missing a header")
        reader.fieldnames = [name.lstrip("#") for name in reader.fieldnames]
        ratio_column = (
            "ratio_corrected" if "ratio_corrected" in reader.fieldnames else "ratio"
        )
        required = {ratio_column, "num_frags"}
        if not required.issubset(reader.fieldnames):
            raise ValueError(
                "DELFI output must contain num_frags and ratio or ratio_corrected"
            )
        rows = list(reader)

    ratios: list[float] = []
    total_fragments = 0.0
    for row in rows:
        try:
            num_frags = float(row["num_frags"])
        except (TypeError, ValueError):
            num_frags = 0.0
        if math.isfinite(num_frags) and num_frags > 0:
            total_fragments += num_frags
        try:
            ratio = float(row[ratio_column])
        except (TypeError, ValueError):
            continue
        if math.isfinite(ratio) and num_frags > 0:
            ratios.append(ratio)
    if not rows:
        raise ValueError("DELFI output contains no regional rows")
    if not ratios:
        raise ValueError("DELFI output contains no usable regional ratios")

    q1 = _quantile(ratios, 0.25)
    q3 = _quantile(ratios, 0.75)
    return {
        "delfi_mean_short_long_ratio": statistics.fmean(ratios),
        "delfi_median_short_long_ratio": statistics.median(ratios),
        "delfi_ratio_sd": statistics.pstdev(ratios),
        "delfi_ratio_q1": q1,
        "delfi_ratio_q3": q3,
        "delfi_ratio_iqr": q3 - q1,
        "delfi_total_fragments_represented": total_fragments,
        "delfi_usable_windows": len(ratios),
        "delfi_total_windows": len(rows),
        "delfi_fraction_usable_windows": len(ratios) / len(rows),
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
    parser.add_argument("--delfi", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    write_summary(summarize_delfi(args.delfi), args.output)


if __name__ == "__main__":
    main()
