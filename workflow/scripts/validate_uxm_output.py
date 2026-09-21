#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


def validate(input_csv: str | Path, output_json: str | Path, tolerance: float) -> dict:
    input_path = Path(input_csv)
    with input_path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or reader.fieldnames[0] != "CellType":
            raise ValueError("UXM output must begin with a CellType column")
        samples = reader.fieldnames[1:]
        if not samples:
            raise ValueError("UXM output contains no sample columns")
        totals = {sample: 0.0 for sample in samples}
        cell_types = 0
        for row in reader:
            if not row.get("CellType"):
                raise ValueError("UXM output contains an empty CellType")
            cell_types += 1
            for sample in samples:
                try:
                    value = float(row[sample])
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        f"UXM output has a non-numeric value for {sample}"
                    ) from exc
                if not math.isfinite(value) or value < 0:
                    raise ValueError(
                        f"UXM output has an invalid proportion for {sample}: {value}"
                    )
                totals[sample] += value
        if cell_types == 0:
            raise ValueError("UXM output contains no tissue/cell-type rows")
        bad = {
            sample: total
            for sample, total in totals.items()
            if abs(total - 1.0) > tolerance
        }
        if bad:
            details = ", ".join(f"{sample}={total:.7f}" for sample, total in bad.items())
            raise ValueError(
                f"UXM sample proportions do not sum to 1 within {tolerance}: {details}"
            )

    report = {
        "status": "ok",
        "input": str(input_path.resolve(strict=False)),
        "sample_count": len(samples),
        "samples": samples,
        "cell_type_count": cell_types,
        "column_sums": totals,
        "sum_tolerance": tolerance,
    }
    output_path = Path(output_json)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2) + "\n")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate UXM proportion output.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sum-tolerance", type=float, default=1e-5)
    args = parser.parse_args()
    validate(args.input, args.output, args.sum_tolerance)


if __name__ == "__main__":
    main()
