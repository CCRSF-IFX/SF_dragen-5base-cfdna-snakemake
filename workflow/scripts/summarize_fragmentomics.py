#!/usr/bin/env python3
"""Merge per-module metrics and record per-sample machine-readable provenance."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path


EXPECTED_COLUMNS = ["metric", "value", "unit", "definition"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--bam-validation", required=True)
    parser.add_argument("--summary", action="append", default=[])
    parser.add_argument("--parameters-json", required=True)
    parser.add_argument("--resources-json", required=True)
    parser.add_argument("--finaletoolkit-version", required=True)
    parser.add_argument("--repository", required=True)
    parser.add_argument("--output-summary", required=True)
    parser.add_argument("--output-provenance", required=True)
    return parser.parse_args()


def module_from_path(path: Path) -> str:
    known = {"fragment_length", "delfi", "end_motifs"}
    matches = known.intersection(path.parts)
    if len(matches) != 1:
        raise ValueError(f"Cannot determine module from summary path: {path}")
    return matches.pop()


def read_metrics(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != EXPECTED_COLUMNS:
            raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
        return list(reader)


def git_commit(repository: Path) -> str | None:
    result = subprocess.run(
        ["git", "-C", str(repository), "rev-parse", "HEAD"],
        check=False,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip() if result.returncode == 0 else None


def main() -> None:
    args = parse_args()
    metrics: list[dict[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for raw_path in args.summary:
        path = Path(raw_path)
        module = module_from_path(path)
        for row in read_metrics(path):
            key = (module, row["metric"])
            if key in seen:
                raise ValueError(f"Duplicate metric: {module}.{row['metric']}")
            seen.add(key)
            metrics.append({"sample": args.sample, "module": module, **row})

    output_summary = Path(args.output_summary)
    output_summary.parent.mkdir(parents=True, exist_ok=True)
    with output_summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["sample", "module", *EXPECTED_COLUMNS],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(metrics)

    validation = json.loads(Path(args.bam_validation).read_text(encoding="utf-8"))
    provenance = {
        "schema_version": "fragmentomics-provenance-v1",
        "sample": args.sample,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "reference_build": "GRCh38",
        "software": {"FinaleToolkit": args.finaletoolkit_version},
        "bam": validation["bam"],
        "bai": validation["bai"],
        "bam_validation": validation["checks"],
        "parameters": json.loads(args.parameters_json),
        "resources": json.loads(args.resources_json),
        "pipeline_git_commit": git_commit(Path(args.repository).resolve()),
        "summary_metric_count": len(metrics),
    }
    output_provenance = Path(args.output_provenance)
    output_provenance.parent.mkdir(parents=True, exist_ok=True)
    output_provenance.write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
