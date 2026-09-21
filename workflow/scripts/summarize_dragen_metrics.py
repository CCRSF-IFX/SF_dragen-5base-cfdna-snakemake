#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def summarize(sample: str, paths: list[str], output: str) -> None:
    rows = []
    for raw_path in paths:
        path = Path(raw_path)
        with path.open(newline="", encoding="utf-8") as handle:
            for number, fields in enumerate(csv.reader(handle), start=1):
                if len(fields) < 4 or not fields[2].strip():
                    continue
                rows.append({
                    "sample": sample,
                    "section": fields[0].strip(),
                    "metric": fields[2].strip(),
                    "value": fields[3].strip(),
                    "percent": fields[4].strip() if len(fields) > 4 else "",
                    "source": path.name,
                    "source_row": number,
                })
    if not rows:
        raise ValueError("No DRAGEN metrics were parsed")
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)
    columns = ["sample", "section", "metric", "value", "percent", "source", "source_row"]
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--metric-file", action="append", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    summarize(args.sample, args.metric_file, args.output)


if __name__ == "__main__":
    main()
