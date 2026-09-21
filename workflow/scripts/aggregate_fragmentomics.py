#!/usr/bin/env python3
"""Concatenate per-sample fragmentomics metric rows without cohort inference."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


COLUMNS = ["sample", "module", "metric", "value", "unit", "definition"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("inputs", nargs="+")
    args = parser.parse_args()

    rows: list[dict[str, str]] = []
    for raw_path in args.inputs:
        path = Path(raw_path)
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames != COLUMNS:
                raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
            rows.extend(reader)

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
