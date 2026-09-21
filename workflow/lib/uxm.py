from __future__ import annotations

import shlex
from pathlib import Path, PurePosixPath
from typing import Any, Mapping, Sequence


class UxmConfigError(ValueError):
    """Raised when UXM tissue-of-origin configuration is invalid."""


def _mapping(value: Mapping[str, Any], key: str, context: str) -> Mapping[str, Any]:
    result = value.get(key)
    if not isinstance(result, Mapping):
        raise UxmConfigError(f"{context}.{key} must be a mapping")
    return result


def _text(value: Mapping[str, Any], key: str, context: str) -> str:
    result = value.get(key)
    if not isinstance(result, str) or not result.strip():
        raise UxmConfigError(f"{context}.{key} must be a non-empty string")
    return result.strip()


def _integer(
    value: Mapping[str, Any], key: str, context: str, minimum: int = 0
) -> int:
    result = value.get(key)
    if not isinstance(result, int) or isinstance(result, bool) or result < minimum:
        raise UxmConfigError(
            f"{context}.{key} must be an integer >= {minimum}; got {result!r}"
        )
    return result


def _resolve(path: str, base_dir: str | Path | None) -> Path:
    result = Path(path).expanduser()
    if not result.is_absolute() and base_dir is not None:
        result = Path(base_dir) / result
    return result.resolve(strict=False)


def validate_uxm_config(
    config: Mapping[str, Any],
    *,
    available_samples: Sequence[str] | None = None,
    base_dir: str | Path | None = None,
    check_paths: bool | None = None,
) -> None:
    """Validate UXM configuration without requiring site files when disabled."""
    uxm = _mapping(config, "uxm", "config")
    enabled = uxm.get("enabled")
    if not isinstance(enabled, bool):
        raise UxmConfigError("uxm.enabled must be true or false")
    if check_paths is None:
        check_paths = enabled

    samples = uxm.get("samples")
    if samples is not None:
        if (
            not isinstance(samples, list)
            or not samples
            or any(not isinstance(sample, str) or not sample for sample in samples)
        ):
            raise UxmConfigError("uxm.samples must be null or a non-empty list of sample IDs")
        if len(samples) != len(set(samples)):
            raise UxmConfigError("uxm.samples must not contain duplicate sample IDs")
        if available_samples is not None:
            unknown = sorted(set(samples) - set(available_samples))
            if unknown:
                raise UxmConfigError(
                    "uxm.samples contains IDs absent from the authoritative FASTQ manifest: "
                    + ", ".join(unknown)
                )

    converter = _mapping(uxm, "converter", "uxm")
    _text(converter, "script", "uxm.converter")
    _integer(converter, "mapq", "uxm.converter")
    _integer(converter, "exclude_flags", "uxm.converter")
    _integer(converter, "min_cpg", "uxm.converter", 1)

    software = _mapping(uxm, "software", "uxm")
    _text(software, "uxm_executable", "uxm.software")
    if _text(software, "uxm_version", "uxm.software") != "0.1.0":
        raise UxmConfigError("uxm.software.uxm_version must be '0.1.0'")
    _text(software, "wgbs_tools_dir", "uxm.software")
    if _text(software, "wgbs_tools_version", "uxm.software") != "0.3.0":
        raise UxmConfigError("uxm.software.wgbs_tools_version must be '0.3.0'")

    resources = _mapping(uxm, "resources", "uxm")
    for key in ("cpg_bed", "reference_fasta", "atlas"):
        _text(resources, key, "uxm.resources")

    bam_inputs = _mapping(uxm, "bam_inputs", "uxm")
    overrides = bam_inputs.get("overrides", {})
    if not isinstance(overrides, Mapping):
        raise UxmConfigError("uxm.bam_inputs.overrides must be a mapping")
    for sample, override in overrides.items():
        if not isinstance(override, Mapping):
            raise UxmConfigError(f"uxm.bam_inputs.overrides.{sample} must be a mapping")
        _text(override, "bam", f"uxm.bam_inputs.overrides.{sample}")
        _text(override, "bai", f"uxm.bam_inputs.overrides.{sample}")

    deconvolution = _mapping(uxm, "deconvolution", "uxm")
    _integer(deconvolution, "threads", "uxm.deconvolution", 1)
    _integer(deconvolution, "read_length", "uxm.deconvolution", 1)
    _text(deconvolution, "memoization_dir", "uxm.deconvolution")
    for key in ("verbose", "force", "debug"):
        if not isinstance(deconvolution.get(key), bool):
            raise UxmConfigError(f"uxm.deconvolution.{key} must be true or false")

    if check_paths:
        path_checks = {
            "uxm.converter.script": _text(converter, "script", "uxm.converter"),
            "uxm.software.uxm_executable": _text(
                software, "uxm_executable", "uxm.software"
            ),
            "uxm.software.wgbs_tools_dir": _text(
                software, "wgbs_tools_dir", "uxm.software"
            ),
            "uxm.resources.cpg_bed": _text(resources, "cpg_bed", "uxm.resources"),
            "uxm.resources.reference_fasta": _text(
                resources, "reference_fasta", "uxm.resources"
            ),
            "uxm.resources.atlas": _text(resources, "atlas", "uxm.resources"),
        }
        missing = [
            f"{name}: {_resolve(path, base_dir)}"
            for name, path in path_checks.items()
            if not _resolve(path, base_dir).exists()
        ]
        cpg_index = _resolve(path_checks["uxm.resources.cpg_bed"], base_dir)
        if not Path(str(cpg_index) + ".csi").is_file() and not Path(
            str(cpg_index) + ".tbi"
        ).is_file():
            missing.append(f"CpG dictionary index: {cpg_index}.csi or {cpg_index}.tbi")
        reference = _resolve(path_checks["uxm.resources.reference_fasta"], base_dir)
        if not Path(str(reference) + ".fai").is_file():
            missing.append(f"reference FASTA index: {reference}.fai")
        if missing:
            raise UxmConfigError(
                "Missing required UXM file(s):\n  - " + "\n  - ".join(missing)
            )


def resolve_uxm_bam(
    config: Mapping[str, Any], sample: str, outdir: str | Path
) -> tuple[str, str]:
    """Resolve a sample override or the production DRAGEN BAM and index."""
    uxm = _mapping(config, "uxm", "config")
    bam_inputs = _mapping(uxm, "bam_inputs", "uxm")
    overrides = bam_inputs.get("overrides", {})
    override = overrides.get(sample) if isinstance(overrides, Mapping) else None
    if override is not None:
        if not isinstance(override, Mapping):
            raise UxmConfigError(f"uxm.bam_inputs.overrides.{sample} must be a mapping")
        return (
            _text(override, "bam", f"uxm.bam_inputs.overrides.{sample}"),
            _text(override, "bai", f"uxm.bam_inputs.overrides.{sample}"),
        )

    bam_template = bam_inputs.get("bam_template") or str(
        PurePosixPath(str(outdir)) / "dragen" / "{sample}" / "{sample}_tumor.bam"
    )
    bai_template = bam_inputs.get("bai_template") or str(bam_template) + ".bai"
    if not isinstance(bam_template, str) or not isinstance(bai_template, str):
        raise UxmConfigError("uxm BAM templates must be strings or null")
    try:
        return bam_template.format(sample=sample), bai_template.format(sample=sample)
    except KeyError as exc:
        raise UxmConfigError(
            "uxm BAM templates may contain only the {sample} placeholder"
        ) from exc


def build_deconvolution_command(
    uxm: Mapping[str, Any], pats: Sequence[str], output: str, threads: int
) -> str:
    """Build the deterministic cohort-level UXM deconvolution command."""
    if not pats:
        raise UxmConfigError("UXM deconvolution requires at least one PAT file")
    software = _mapping(uxm, "software", "uxm")
    resources = _mapping(uxm, "resources", "uxm")
    settings = _mapping(uxm, "deconvolution", "uxm")
    command = [
        _text(software, "uxm_executable", "uxm.software"),
        "deconv",
        *pats,
        "--output",
        output,
        "--atlas",
        _text(resources, "atlas", "uxm.resources"),
        "--tmp_dir",
        _text(settings, "memoization_dir", "uxm.deconvolution"),
        "--threads",
        str(threads),
        "--rlen",
        str(_integer(settings, "read_length", "uxm.deconvolution", 1)),
    ]
    if settings["verbose"]:
        command.append("--verbose")
    if settings["force"]:
        command.append("--force")
    if settings["debug"]:
        command.append("--debug")
    return shlex.join(command)
