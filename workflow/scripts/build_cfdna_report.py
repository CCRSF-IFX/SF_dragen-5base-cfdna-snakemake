#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import html
from pathlib import Path


HEADLINES = {
    (".mapping_metrics.csv", "MAPPING/ALIGNING SUMMARY", "Total input reads"),
    (".mapping_metrics.csv", "MAPPING/ALIGNING SUMMARY", "Number of duplicate marked reads"),
    (".mapping_metrics.csv", "MAPPING/ALIGNING SUMMARY", "Mapped reads"),
    (".wgs_coverage_metrics.csv", "COVERAGE SUMMARY", "Average alignment coverage over genome"),
    (".wgs_coverage_metrics.csv", "COVERAGE SUMMARY", "Uniformity of coverage (PCT > 0.2*mean) over genome"),
    (".methyl_metrics.csv", "METHYL CALLING", "Mapping efficiency (%)"),
    (".methyl_metrics.csv", "METHYL CALLING", "Methylated C's in CpG context"),
}


def read_tsv(path: str) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_html(title: str, rows: list[dict[str, str]], output: str, multiqc: str | None = None) -> None:
    columns = list(rows[0]) if rows else []
    parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title>",
             "<style>body{font-family:sans-serif;margin:2rem}table{border-collapse:collapse}th,td{border:1px solid #bbb;padding:.35rem;text-align:left}</style></head><body>",
             f"<h1>{html.escape(title)}</h1>"]
    if multiqc:
        parts.append(f"<p>Detailed QC: <a href='{html.escape(multiqc)}'>MultiQC report</a></p>")
    parts.append("<table><thead><tr>" + "".join(f"<th>{html.escape(c)}</th>" for c in columns) + "</tr></thead><tbody>")
    for row in rows:
        parts.append("<tr>" + "".join(f"<td>{html.escape(str(row.get(c, '')))}</td>" for c in columns) + "</tr>")
    parts.append("</tbody></table></body></html>\n")
    Path(output).write_text("".join(parts), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    sample = sub.add_parser("sample")
    sample.add_argument("--sample", required=True)
    sample.add_argument("--dragen-metrics", required=True)
    sample.add_argument("--variant-summary")
    sample.add_argument("--fragmentomics-summary")
    sample.add_argument("--maf")
    sample.add_argument("--damage-estimate")
    sample.add_argument("--multiqc")
    sample.add_argument("--output-tsv", required=True)
    sample.add_argument("--output-html", required=True)
    cohort = sub.add_parser("cohort")
    cohort.add_argument("--input", action="append", required=True)
    cohort.add_argument("--output-tsv", required=True)
    cohort.add_argument("--output-html", required=True)
    args = parser.parse_args()

    if args.mode == "sample":
        rows = []
        for row in read_tsv(args.dragen_metrics):
            key = next(
                (
                    expected
                    for expected in HEADLINES
                    if row["source"].endswith(expected[0])
                    and row["section"] == expected[1]
                    and row["metric"] == expected[2]
                ),
                None,
            )
            if key:
                rows.append({"sample": args.sample, "module": "dragen_qc", "metric": row["metric"], "value": row["value"], "unit": row["percent"]})
        if args.variant_summary:
            for row in read_tsv(args.variant_summary):
                rows.append({"sample": args.sample, "module": "annotation", "metric": row["metric"], "value": row["value"], "unit": "count"})
        if args.fragmentomics_summary:
            for row in read_tsv(args.fragmentomics_summary):
                rows.append({key: row[key] for key in ("sample", "module", "metric", "value", "unit")})
        if args.maf:
            rows.append({"sample": args.sample, "module": "vcf2maf", "metric": "tumor_only_maf", "value": str(Path(args.maf).resolve()), "unit": "path"})
        if args.damage_estimate:
            rows.append({"sample": args.sample, "module": "dna_damage", "metric": "estimate_table", "value": str(Path(args.damage_estimate).resolve()), "unit": "path"})
        columns = ["sample", "module", "metric", "value", "unit"]
        Path(args.output_tsv).parent.mkdir(parents=True, exist_ok=True)
        with open(args.output_tsv, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)
        write_html(
            f"cfDNA pipeline report: {args.sample}", rows, args.output_html,
            Path(args.multiqc).name if args.multiqc else None,
        )
    else:
        rows = [row for path in args.input for row in read_tsv(path)]
        columns = ["sample", "module", "metric", "value", "unit"]
        Path(args.output_tsv).parent.mkdir(parents=True, exist_ok=True)
        with open(args.output_tsv, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)
        write_html("cfDNA cohort pipeline report", rows, args.output_html)


if __name__ == "__main__":
    main()
