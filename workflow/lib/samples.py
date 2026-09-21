from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence, Tuple

REQUIRED_COLUMNS: Tuple[str, ...] = (
    "RGID",
    "RGSM",
    "RGLB",
    "RGPL",
    "Lane",
    "Read1File",
    "Read2File",
)


class ManifestError(ValueError):
    """Raised when the DRAGEN FASTQ-list manifest is invalid."""


@dataclass(frozen=True)
class FastqRow:
    rgid: str
    sample: str
    library: str
    platform: str
    lane: str
    read1: Path
    read2: Path


def _nonempty(value: str | None) -> str:
    return (value or "").strip()


def _resolve_fastq(path_text: str, manifest_dir: Path) -> Path:
    path = Path(path_text).expanduser()
    if not path.is_absolute():
        path = manifest_dir / path
    return path.resolve(strict=False)


def load_fastq_list(
    manifest: str | Path,
    *,
    check_files: bool = False,
    require_illumina: bool = True,
) -> tuple[list[str], dict[str, list[FastqRow]]]:
    """Load and validate a DRAGEN-format FASTQ list.

    The manifest, not any contrast/pair file, is the authoritative sample list.
    Multiple rows per sample are supported for multi-lane/multi-read-group data.
    """
    manifest_path = Path(manifest).expanduser().resolve(strict=False)
    if not manifest_path.is_file():
        raise ManifestError(f"FASTQ manifest does not exist: {manifest_path}")

    rows_by_sample: Dict[str, List[FastqRow]] = defaultdict(list)
    seen_read_groups: set[tuple[str, str]] = set()
    errors: list[str] = []

    with manifest_path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        missing = [column for column in REQUIRED_COLUMNS if column not in fieldnames]
        if missing:
            raise ManifestError(
                "FASTQ manifest is missing required columns: " + ", ".join(missing)
            )

        for line_number, raw in enumerate(reader, start=2):
            values = {column: _nonempty(raw.get(column)) for column in REQUIRED_COLUMNS}
            blank = [column for column, value in values.items() if not value]
            if blank:
                errors.append(
                    f"line {line_number}: blank required value(s): {', '.join(blank)}"
                )
                continue

            if require_illumina and values["RGPL"].lower() != "illumina":
                errors.append(
                    f"line {line_number}: RGPL must be Illumina for this workflow; "
                    f"got {values['RGPL']!r}"
                )

            read1 = _resolve_fastq(values["Read1File"], manifest_path.parent)
            read2 = _resolve_fastq(values["Read2File"], manifest_path.parent)
            if read1 == read2:
                errors.append(f"line {line_number}: Read1File and Read2File are identical")

            key = (values["RGSM"], values["RGID"])
            if key in seen_read_groups:
                errors.append(
                    f"line {line_number}: duplicate read group RGSM={key[0]!r}, RGID={key[1]!r}"
                )
            seen_read_groups.add(key)

            if check_files:
                if not read1.is_file():
                    errors.append(f"line {line_number}: R1 FASTQ does not exist: {read1}")
                if not read2.is_file():
                    errors.append(f"line {line_number}: R2 FASTQ does not exist: {read2}")

            rows_by_sample[values["RGSM"]].append(
                FastqRow(
                    rgid=values["RGID"],
                    sample=values["RGSM"],
                    library=values["RGLB"],
                    platform=values["RGPL"],
                    lane=values["Lane"],
                    read1=read1,
                    read2=read2,
                )
            )

    if errors:
        formatted = "\n  - ".join(errors)
        raise ManifestError(f"Invalid FASTQ manifest {manifest_path}:\n  - {formatted}")
    if not rows_by_sample:
        raise ManifestError(f"FASTQ manifest contains no samples: {manifest_path}")

    # Preserve first appearance order from the CSV rather than sorting sample IDs.
    samples = list(rows_by_sample)
    return samples, dict(rows_by_sample)


def write_sample_fastq_list(
    sample: str,
    rows_by_sample: Mapping[str, Sequence[FastqRow]],
    output: str | Path,
) -> Path:
    """Write a deterministic DRAGEN FASTQ list containing only one sample.

    Input FASTQs are referenced by their resolved paths and are never opened or
    copied. Row order is retained from the authoritative source manifest so lane
    and read-group order remains stable.
    """
    rows = rows_by_sample.get(sample)
    if not rows:
        raise ManifestError(f"Sample {sample!r} is not present in the FASTQ manifest")

    for row in rows:
        if row.sample != sample:
            raise ManifestError(
                f"FASTQ row sample {row.sample!r} does not match requested sample {sample!r}"
            )

    output_path = Path(output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(REQUIRED_COLUMNS)
        for row in rows:
            writer.writerow(
                [
                    row.rgid,
                    row.sample,
                    row.library,
                    row.platform,
                    row.lane,
                    str(row.read1),
                    str(row.read2),
                ]
            )
    return output_path
