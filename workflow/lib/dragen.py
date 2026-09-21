from __future__ import annotations

import shlex
from pathlib import Path
from typing import Any, Mapping


class DragenConfigError(ValueError):
    """Raised when production DRAGEN command configuration is incomplete."""


def _mapping(config: Mapping[str, Any], key: str) -> Mapping[str, Any]:
    value = config.get(key)
    if not isinstance(value, Mapping):
        raise DragenConfigError(f"Configuration section {key!r} must be a mapping")
    return value


def _required_text(config: Mapping[str, Any], key: str, context: str) -> str:
    value = config.get(key)
    if not isinstance(value, str) or not value.strip():
        raise DragenConfigError(f"{context}.{key} must be a non-empty string")
    return value.strip()


def _enabled(config: Mapping[str, Any], key: str) -> bool:
    value = config.get(key)
    if not isinstance(value, bool):
        raise DragenConfigError(f"analysis.{key} must be true or false")
    return value


def build_dragen_args(
    config: Mapping[str, Any],
    *,
    sample: str,
    fastq_list: str | Path,
    output_dir: str | Path,
    intermediate_dir: str | Path,
) -> list[str]:
    """Build one deterministic DRAGEN 5-base tumor-only WGS invocation."""
    if not sample:
        raise DragenConfigError("sample must be non-empty")

    analysis = _mapping(config, "analysis")
    dragen = _mapping(config, "dragen")
    resources = _mapping(config, "resources")

    version = _required_text(dragen, "version", "dragen")
    if version != "4.5.4":
        raise DragenConfigError(
            f"dragen.version must be '4.5.4' for this workflow; got {version!r}"
        )

    if analysis.get("somatic_mode") != "tumor_only":
        raise DragenConfigError("analysis.somatic_mode must be 'tumor_only'")

    methylation = _enabled(analysis, "methylation")
    small_variants = _enabled(analysis, "small_variants")
    cnv = _enabled(analysis, "cnv")
    sv = _enabled(analysis, "sv")
    annotation = _enabled(analysis, "annotation")
    if annotation and not small_variants:
        raise DragenConfigError(
            "analysis.annotation requires analysis.small_variants=true"
        )

    args = [
        _required_text(dragen, "executable", "dragen"),
        "--force",
        "--ref-dir",
        _required_text(dragen, "reference_dir", "dragen"),
        "--tumor-fastq-list",
        str(fastq_list),
        "--tumor-fastq-list-sample-id",
        sample,
        "--output-directory",
        str(output_dir),
        "--output-file-prefix",
        sample,
        "--intermediate-results-dir",
        str(intermediate_dir),
        "--enable-map-align",
        "true",
        "--enable-map-align-output",
        "true",
        "--output-format",
        "BAM",
        "--enable-sort",
        "true",
        "--enable-duplicate-marking",
        "true",
        "--enable-bam-indexing",
        "true",
    ]

    if methylation:
        args.extend(
            [
                "--methylation-conversion",
                "illumina",
                "--methylation-generate-mbias-report",
                "true",
                "--mbias-report-include-overlaps",
                "false",
                "--methylation-generate-cytosine-report",
                "true",
                "--methylation-compress-cx-report",
                "true",
            ]
        )

    if small_variants:
        args.extend(
            [
                "--enable-variant-caller",
                "true",
                "--vc-systematic-noise",
                _required_text(resources, "snv_systematic_noise", "resources"),
            ]
        )

    if cnv:
        args.extend(
            [
                "--enable-cnv",
                "true",
                "--cnv-population-b-allele-vcf",
                _required_text(
                    resources,
                    "cnv_population_b_allele_vcf",
                    "resources",
                ),
                "--cnv-enable-self-normalization",
                "true",
            ]
        )

    if sv:
        args.extend(
            [
                "--enable-sv",
                "true",
                "--sv-systematic-noise",
                _required_text(resources, "sv_systematic_noise", "resources"),
            ]
        )

    if annotation:
        args.extend(
            [
                "--enable-variant-annotation",
                "true",
                "--vc-enable-germline-tagging",
                "true",
                "--variant-annotation-data",
                _required_text(
                    resources, "variant_annotation_data", "resources"
                ),
                "--variant-annotation-assembly",
                "GRCh38",
            ]
        )

    return args


def build_dragen_command(config: Mapping[str, Any], **kwargs: Any) -> str:
    """Return a shell-safe representation suitable for Snakemake command display."""
    return shlex.join(build_dragen_args(config, **kwargs))
