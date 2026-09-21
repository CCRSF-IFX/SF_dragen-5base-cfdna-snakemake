from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping


class PostprocessingConfigError(ValueError):
    pass


def validate_postprocessing_config(
    config: Mapping[str, Any], *, base_dir: str | Path | None = None, check_paths: bool | None = None
) -> None:
    section = config.get("postprocessing")
    if not isinstance(section, Mapping):
        raise PostprocessingConfigError("postprocessing must be a mapping")
    enabled = section.get("enabled")
    if not isinstance(enabled, bool):
        raise PostprocessingConfigError("postprocessing.enabled must be true or false")
    if check_paths is None:
        check_paths = enabled
    for name in ("fastqc", "annotation", "vcf2maf", "dna_damage", "multiqc", "report"):
        module = section.get(name)
        if not isinstance(module, Mapping) or not isinstance(module.get("enabled"), bool):
            raise PostprocessingConfigError(f"postprocessing.{name}.enabled must be true or false")
    kmers = section["fastqc"].get("kmers")
    if not isinstance(kmers, int) or isinstance(kmers, bool) or not 2 <= kmers <= 10:
        raise PostprocessingConfigError("postprocessing.fastqc.kmers must be an integer from 2 to 10")
    if section["multiqc"]["enabled"] and not section["fastqc"]["enabled"]:
        raise PostprocessingConfigError("postprocessing.multiqc requires postprocessing.fastqc.enabled=true")
    annotation = section["annotation"]
    if annotation.get("backend") not in {"dragen_nirvana", "vep98"}:
        raise PostprocessingConfigError(
            "postprocessing.annotation.backend must be 'dragen_nirvana' or 'vep98'"
        )
    if annotation.get("pass_filter") != "PASS":
        raise PostprocessingConfigError("postprocessing.annotation.pass_filter must be 'PASS'")
    include_frag = section["report"].get("include_fragmentomics_when_enabled")
    if not isinstance(include_frag, bool):
        raise PostprocessingConfigError(
            "postprocessing.report.include_fragmentomics_when_enabled must be true or false"
        )
    if enabled and annotation["enabled"] and not config.get("analysis", {}).get("annotation"):
        raise PostprocessingConfigError(
            "enabled postprocessing annotation requires analysis.annotation=true"
        )
    if section["vcf2maf"]["enabled"] and annotation.get("backend") != "vep98":
        raise PostprocessingConfigError(
            "postprocessing.vcf2maf requires postprocessing.annotation.backend='vep98'"
        )
    if section["vcf2maf"]["enabled"] and config.get("analysis", {}).get("somatic_mode") != "tumor_only":
        raise PostprocessingConfigError(
            "this cfDNA workflow supports vcf2maf only in tumor_only mode"
        )
    vep = annotation.get("vep98")
    if not isinstance(vep, Mapping):
        raise PostprocessingConfigError("postprocessing.annotation.vep98 must be a mapping")
    if vep.get("cache_version") != 98 or vep.get("assembly") != "GRCh38":
        raise PostprocessingConfigError("VEP must use cache_version 98 and assembly GRCh38")
    for key in ("cache_dir", "fasta", "species", "engine_version", "path_prefix"):
        if not isinstance(vep.get(key), str) or not vep[key].strip():
            raise PostprocessingConfigError(f"postprocessing.annotation.vep98.{key} must be set")
    damage = section["dna_damage"]
    sample_reads = damage.get("sample_reads")
    if not isinstance(sample_reads, int) or isinstance(sample_reads, bool) or sample_reads <= 0:
        raise PostprocessingConfigError("postprocessing.dna_damage.sample_reads must be positive")
    for key in ("base_quality", "mapping_quality", "estimator_quality", "min_coverage", "max_coverage"):
        value = damage.get(key)
        if not isinstance(value, int) or isinstance(value, bool) or value < 0:
            raise PostprocessingConfigError(f"postprocessing.dna_damage.{key} must be a non-negative integer")
    if damage["min_coverage"] > damage["max_coverage"]:
        raise PostprocessingConfigError("postprocessing.dna_damage coverage range is invalid")
    if damage.get("soft_masked") not in {0, 1}:
        raise PostprocessingConfigError("postprocessing.dna_damage.soft_masked must be 0 or 1")
    for key in ("reference_fasta", "r_libs", "path_prefix"):
        if not isinstance(damage.get(key), str) or not damage[key].strip():
            raise PostprocessingConfigError(f"postprocessing.dna_damage.{key} must be set")
    software = section.get("software")
    if not isinstance(software, Mapping):
        raise PostprocessingConfigError("postprocessing.software must be a mapping")
    for key in (
        "fastqc", "bcftools", "bgzip", "tabix", "multiqc", "vep", "vcf2maf",
        "bbtools_reformat", "split_mapped_reads", "estimate_damage", "plot_damage",
        "cohort_damage_plot", "rscript",
    ):
        value = software.get(key)
        if not isinstance(value, str) or not value.strip():
            raise PostprocessingConfigError(f"postprocessing.software.{key} must be a non-empty string")
        if check_paths and "/" in value:
            path = Path(value).expanduser()
            if not path.is_absolute() and base_dir is not None:
                path = Path(base_dir) / path
            if not path.is_file():
                raise PostprocessingConfigError(f"Missing postprocessing executable {key}: {path}")


def validate_delivery_config(
    config: Mapping[str, Any], *, base_dir: str | Path | None = None, check_paths: bool | None = None
) -> None:
    section = config.get("delivery")
    if not isinstance(section, Mapping):
        raise PostprocessingConfigError("delivery must be a mapping")
    for key in ("enabled", "allow_external_side_effects", "institutional_report", "dme_registration", "email", "archive_copy"):
        if not isinstance(section.get(key), bool):
            raise PostprocessingConfigError(f"delivery.{key} must be true or false")
    if section["enabled"] and not all(
        section[key] for key in ("institutional_report", "dme_registration", "email", "archive_copy")
    ):
        raise PostprocessingConfigError(
            "enabled production delivery requires report, DME, email, and archive_copy"
        )
    if check_paths is None:
        check_paths = bool(section["enabled"])
    metadata = section.get("metadata")
    software = section.get("software")
    if not isinstance(metadata, Mapping) or not isinstance(software, Mapping):
        raise PostprocessingConfigError("delivery.metadata and delivery.software must be mappings")
    for key in ("project_name", "run_name", "flowcell", "pi_name", "csas", "date"):
        if section["enabled"] and not metadata.get(key):
            raise PostprocessingConfigError(f"delivery.metadata.{key} is required when delivery is enabled")
    for key in ("metadata_file", "unaligned_dir", "run_info_xml", "run_parameters_xml", "archive_root"):
        value = metadata.get(key)
        if section["enabled"] and (not isinstance(value, str) or not value.strip()):
            raise PostprocessingConfigError(f"delivery.metadata.{key} is required when delivery is enabled")
        if check_paths and value:
            path = Path(value).expanduser()
            if not path.is_absolute() and base_dir is not None:
                path = Path(base_dir) / path
            expected = path.is_dir() if key in {"unaligned_dir", "archive_root"} else path.is_file()
            if not expected:
                raise PostprocessingConfigError(f"Missing delivery resource {key}: {path}")
    for key in ("generate_reports", "dragen_report", "word_report", "meta2json", "sendmail"):
        value = software.get(key)
        if not isinstance(value, str) or not value.strip():
            raise PostprocessingConfigError(f"delivery.software.{key} must be a non-empty string")
        if check_paths and "/" in value and not Path(value).is_file():
            raise PostprocessingConfigError(f"Missing delivery executable {key}: {value}")
