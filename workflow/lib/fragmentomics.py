from __future__ import annotations

import shlex
from pathlib import Path, PurePosixPath
from typing import Any, Mapping


class FragmentomicsConfigError(ValueError):
    """Raised when fragmentomics configuration is incomplete or inconsistent."""


def _mapping(config: Mapping[str, Any], key: str, context: str) -> Mapping[str, Any]:
    value = config.get(key)
    if not isinstance(value, Mapping):
        raise FragmentomicsConfigError(f"{context}.{key} must be a mapping")
    return value


def _bool(config: Mapping[str, Any], key: str, context: str) -> bool:
    value = config.get(key)
    if not isinstance(value, bool):
        raise FragmentomicsConfigError(f"{context}.{key} must be true or false")
    return value


def _integer(config: Mapping[str, Any], key: str, context: str, minimum: int = 0) -> int:
    value = config.get(key)
    if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
        raise FragmentomicsConfigError(
            f"{context}.{key} must be an integer >= {minimum}; got {value!r}"
        )
    return value


def _text(config: Mapping[str, Any], key: str, context: str) -> str:
    value = config.get(key)
    if not isinstance(value, str) or not value.strip():
        raise FragmentomicsConfigError(f"{context}.{key} must be a non-empty string")
    return value.strip()


def _resolve(path: str, base_dir: str | Path | None) -> Path:
    resolved = Path(path).expanduser()
    if not resolved.is_absolute() and base_dir is not None:
        resolved = Path(base_dir) / resolved
    return resolved.resolve(strict=False)


def validate_fragmentomics_config(
    config: Mapping[str, Any],
    *,
    base_dir: str | Path | None = None,
    check_paths: bool | None = None,
) -> None:
    """Validate the optional v1 module without requiring resources when disabled."""
    fragmentomics = _mapping(config, "fragmentomics", "config")
    enabled = _bool(fragmentomics, "enabled", "fragmentomics")
    if check_paths is None:
        check_paths = enabled

    software = _mapping(fragmentomics, "software", "fragmentomics")
    if _text(software, "version", "fragmentomics.software") != "1.1.0":
        raise FragmentomicsConfigError(
            "fragmentomics.software.version must be '1.1.0' for v1"
        )
    _text(software, "executable", "fragmentomics.software")

    minimum = _integer(fragmentomics, "min_fragment_length", "fragmentomics", 1)
    maximum = _integer(fragmentomics, "max_fragment_length", "fragmentomics", 1)
    if minimum > maximum:
        raise FragmentomicsConfigError(
            "fragmentomics.min_fragment_length must not exceed max_fragment_length"
        )

    fragment_length = _mapping(fragmentomics, "fragment_length", "fragmentomics")
    delfi = _mapping(fragmentomics, "delfi", "fragmentomics")
    end_motifs = _mapping(fragmentomics, "end_motifs", "fragmentomics")
    wps = _mapping(fragmentomics, "wps", "fragmentomics")
    for name, section in (
        ("fragment_length", fragment_length),
        ("delfi", delfi),
        ("end_motifs", end_motifs),
        ("wps", wps),
    ):
        _bool(section, "enabled", f"fragmentomics.{name}")
        _integer(section, "min_mapq", f"fragmentomics.{name}")

    _integer(fragment_length, "bin_size", "fragmentomics.fragment_length", 1)
    _integer(delfi, "bin_size", "fragmentomics.delfi", 1)
    _integer(delfi, "merge_size", "fragmentomics.delfi", 1)
    _bool(delfi, "gc_correct", "fragmentomics.delfi")
    _bool(delfi, "merge_bins", "fragmentomics.delfi")
    _bool(delfi, "remove_nocov", "fragmentomics.delfi")
    fixed_delfi = {
        "short_min": 100,
        "short_max": 150,
        "long_min": 151,
        "long_max": 220,
    }
    for key, expected in fixed_delfi.items():
        observed = _integer(delfi, key, "fragmentomics.delfi", 1)
        if observed != expected:
            raise FragmentomicsConfigError(
                f"fragmentomics.delfi.{key} must be {expected}; "
                "FinaleToolkit 1.1.0 fixes the DELFI length classes internally"
            )
    if delfi["remove_nocov"]:
        raise FragmentomicsConfigError(
            "fragmentomics.delfi.remove_nocov must be false for GRCh38; "
            "that option removes two hg19-specific windows"
        )

    kmer_length = _integer(end_motifs, "kmer_length", "fragmentomics.end_motifs", 1)
    if kmer_length != 4:
        raise FragmentomicsConfigError(
            "fragmentomics.end_motifs.kmer_length must be 4 for v1"
        )
    _integer(end_motifs, "min_length", "fragmentomics.end_motifs", kmer_length)
    _integer(wps, "min_length", "fragmentomics.wps", 1)
    _integer(wps, "max_length", "fragmentomics.wps", 1)
    _integer(wps, "window_size", "fragmentomics.wps", 1)
    _integer(wps, "interval_size", "fragmentomics.wps", 1)

    resources = _mapping(fragmentomics, "resources", "fragmentomics")
    for key in (
        "reference_fasta",
        "reference_2bit",
        "chrom_sizes",
        "autosome_chrom_sizes",
        "delfi_bins",
        "blacklist",
        "gap",
        "tss_bed",
    ):
        if key not in resources:
            raise FragmentomicsConfigError(
                f"fragmentomics.resources.{key} must be declared (use null only "
                "for the optional reference_2bit)"
            )

    if not resources.get("reference_fasta"):
        raise FragmentomicsConfigError(
            "fragmentomics.resources.reference_fasta is required"
        )
    if delfi["enabled"]:
        for key in ("autosome_chrom_sizes", "delfi_bins", "blacklist", "gap"):
            _text(resources, key, "fragmentomics.resources")
    if wps["enabled"]:
        _text(resources, "chrom_sizes", "fragmentomics.resources")
        _text(resources, "tss_bed", "fragmentomics.resources")
    if end_motifs["enabled"] and not (
        resources.get("reference_2bit") or resources.get("reference_fasta")
    ):
        raise FragmentomicsConfigError(
            "end motifs require reference_2bit or reference_fasta"
        )

    if check_paths:
        path_keys = {"reference_fasta", "chrom_sizes"}
        if resources.get("reference_2bit"):
            path_keys.add("reference_2bit")
        if delfi["enabled"]:
            path_keys.update({"autosome_chrom_sizes", "delfi_bins", "blacklist"})
        if wps["enabled"]:
            path_keys.add("tss_bed")
        missing = []
        for key in sorted(path_keys):
            value = _text(resources, key, "fragmentomics.resources")
            path = _resolve(value, base_dir)
            if not path.is_file():
                missing.append(f"{key}: {path}")
        if missing:
            raise FragmentomicsConfigError(
                "Missing required fragmentomics resource file(s):\n  - "
                + "\n  - ".join(missing)
            )


def resolve_fragmentomics_bam(
    config: Mapping[str, Any], sample: str, outdir: str | Path
) -> tuple[str, str]:
    """Resolve a per-sample BAM/BAI override or the production DRAGEN output."""
    fragmentomics = _mapping(config, "fragmentomics", "config")
    bam_inputs = _mapping(fragmentomics, "bam_inputs", "fragmentomics")
    overrides = bam_inputs.get("overrides", {})
    if not isinstance(overrides, Mapping):
        raise FragmentomicsConfigError(
            "fragmentomics.bam_inputs.overrides must be a mapping"
        )
    override = overrides.get(sample)
    if override is not None:
        if not isinstance(override, Mapping):
            raise FragmentomicsConfigError(
                f"fragmentomics.bam_inputs.overrides.{sample} must be a mapping"
            )
        return (
            _text(override, "bam", f"fragmentomics.bam_inputs.overrides.{sample}"),
            _text(override, "bai", f"fragmentomics.bam_inputs.overrides.{sample}"),
        )

    bam_template = bam_inputs.get("bam_template")
    bai_template = bam_inputs.get("bai_template")
    if bam_template is None:
        bam_template = str(
            PurePosixPath(str(outdir))
            / "dragen"
            / "{sample}"
            / "{sample}_tumor.bam"
        )
    if bai_template is None:
        bai_template = bam_template + ".bai"
    if not isinstance(bam_template, str) or not isinstance(bai_template, str):
        raise FragmentomicsConfigError(
            "fragmentomics BAM templates must be strings or null"
        )
    try:
        return bam_template.format(sample=sample), bai_template.format(sample=sample)
    except KeyError as exc:
        raise FragmentomicsConfigError(
            "fragmentomics BAM templates may contain only the {sample} placeholder"
        ) from exc


def motif_reference(resources: Mapping[str, Any]) -> str:
    value = resources.get("reference_2bit") or resources.get("reference_fasta")
    if not isinstance(value, str) or not value.strip():
        raise FragmentomicsConfigError(
            "end motifs require reference_2bit or reference_fasta"
        )
    return value.strip()


def _command(args: list[str]) -> str:
    return shlex.join(str(arg) for arg in args)


def build_fragment_length_command(
    fragmentomics: Mapping[str, Any], *, bam: str, output: str
) -> str:
    section = fragmentomics["fragment_length"]
    args = [
        fragmentomics["software"]["executable"],
        "frag-length-bins",
        bam,
        "--reference",
        fragmentomics["resources"]["reference_fasta"],
        "--min-length",
        fragmentomics["min_fragment_length"],
        "--max-length",
        fragmentomics["max_fragment_length"],
        "--intersect-policy",
        "midpoint",
        "--bin-size",
        section["bin_size"],
        "--min-mapq",
        section["min_mapq"],
        "--output",
        output,
    ]
    return _command(args)


def build_delfi_command(
    fragmentomics: Mapping[str, Any], *, bam: str, output: str, threads: int
) -> str:
    section = fragmentomics["delfi"]
    resources = fragmentomics["resources"]
    args = [
        fragmentomics["software"]["executable"],
        "delfi",
        bam,
        resources["autosome_chrom_sizes"],
        resources["reference_fasta"],
        resources["delfi_bins"],
        "--blacklist",
        resources["blacklist"],
        "--gap-file",
        resources["gap"],
        "--output",
        output,
        "--no-remove-nocov",
        "--merge-bins" if section["merge_bins"] else "--no-merge-bins",
        "--merge-size",
        section["merge_size"],
        "--min-mapq",
        section["min_mapq"],
        "--threads",
        threads,
    ]
    if not section["gc_correct"]:
        args.append("--no-gc-correct")
    return _command(args)


def build_end_motifs_command(
    fragmentomics: Mapping[str, Any], *, bam: str, output: str, threads: int
) -> str:
    section = fragmentomics["end_motifs"]
    args = [
        fragmentomics["software"]["executable"],
        "end-motifs",
        bam,
        motif_reference(fragmentomics["resources"]),
        "--kmer-length",
        section["kmer_length"],
        "--min-length",
        section["min_length"],
        "--max-length",
        fragmentomics["max_fragment_length"],
        "--strand",
        "both",
        "--min-mapq",
        section["min_mapq"],
        "--threads",
        threads,
        "--output",
        output,
    ]
    return _command(args)


def build_wps_command(
    fragmentomics: Mapping[str, Any], *, bam: str, output: str, threads: int
) -> str:
    section = fragmentomics["wps"]
    resources = fragmentomics["resources"]
    args = [
        fragmentomics["software"]["executable"],
        "wps",
        bam,
        resources["tss_bed"],
        "--reference",
        resources["reference_fasta"],
        "--chrom-sizes",
        resources["chrom_sizes"],
        "--output",
        output,
        "--interval-size",
        section["interval_size"],
        "--window-size",
        section["window_size"],
        "--min-length",
        section["min_length"],
        "--max-length",
        section["max_length"],
        "--min-mapq",
        section["min_mapq"],
        "--threads",
        threads,
    ]
    return _command(args)
