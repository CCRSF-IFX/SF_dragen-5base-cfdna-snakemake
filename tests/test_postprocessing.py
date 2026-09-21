from __future__ import annotations

import gzip
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "workflow" / "lib"))
from postprocessing import (  # noqa: E402
    PostprocessingConfigError,
    validate_delivery_config,
    validate_postprocessing_config,
)


def load_module(name: str, relative: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


dragen_metrics = load_module("summarize_dragen_metrics", "workflow/scripts/summarize_dragen_metrics.py")
vcf_summary = load_module("summarize_vcf", "workflow/scripts/summarize_vcf.py")


def config(enabled: bool = False) -> dict:
    return {
        "postprocessing": {
            "enabled": enabled,
            "fastqc": {"enabled": True, "kmers": 5},
            "annotation": {
                "enabled": True,
                "backend": "vep98",
                "pass_filter": "PASS",
                "vep98": {
                    "cache_version": 98, "assembly": "GRCh38", "cache_dir": "cache",
                    "fasta": "hg38.fa", "species": "homo_sapiens",
                    "engine_version": "109.3", "path_prefix": "vep/bin",
                },
            },
            "vcf2maf": {"enabled": True},
            "dna_damage": {
                "enabled": True, "sample_reads": 5000000, "base_quality": 0,
                "mapping_quality": 10, "estimator_quality": 30,
                "min_coverage": 1, "max_coverage": 100, "soft_masked": 1,
                "reference_fasta": "hg38.fa", "r_libs": "R/library",
                "path_prefix": "samtools/bin",
            },
            "multiqc": {"enabled": True},
            "report": {"enabled": True, "include_fragmentomics_when_enabled": True},
            "software": {
                "fastqc": "fastqc", "bcftools": "bcftools", "bgzip": "bgzip",
                "tabix": "tabix", "multiqc": "multiqc", "vep": "vep",
                "vcf2maf": "vcf2maf.pl", "bbtools_reformat": "reformat.sh",
                "split_mapped_reads": "split.pl", "estimate_damage": "estimate.pl",
                "plot_damage": "plot.R", "cohort_damage_plot": "cohort.R", "rscript": "Rscript",
            },
        },
        "analysis": {"annotation": True, "somatic_mode": "tumor_only"},
    }


class PostprocessingTests(unittest.TestCase):
    def test_disabled_configuration_does_not_require_installed_tools(self):
        validate_postprocessing_config(config(False))

    def test_accepts_pinned_legacy_vep_backend(self):
        value = config()
        validate_postprocessing_config(value)

    def test_rejects_non_grch38_vep98(self):
        value = config()
        value["postprocessing"]["annotation"]["vep98"]["assembly"] = "GRCh37"
        with self.assertRaisesRegex(PostprocessingConfigError, "cache_version 98 and assembly GRCh38"):
            validate_postprocessing_config(value)

    def test_vcf2maf_is_tumor_only(self):
        value = config()
        value["analysis"]["somatic_mode"] = "matched"
        with self.assertRaisesRegex(PostprocessingConfigError, "tumor_only"):
            validate_postprocessing_config(value)

    def test_disabled_delivery_does_not_require_metadata_paths(self):
        validate_delivery_config({"delivery": {
            "enabled": False, "allow_external_side_effects": False,
            "institutional_report": True, "dme_registration": True,
            "email": True, "archive_copy": True, "metadata": {},
            "software": {key: key for key in ("generate_reports", "dragen_report", "word_report", "meta2json", "sendmail")},
        }})

    def test_dragen_metric_rows_are_retained(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "mapping_metrics.csv"
            output = Path(tmp) / "metrics.tsv"
            source.write_text(
                "MAPPING/ALIGNING SUMMARY,,Total input reads,100,100.00\n"
                "MAPPING/ALIGNING SUMMARY,,Mapped reads,95,95.00\n",
                encoding="utf-8",
            )
            dragen_metrics.summarize("S1", [str(source)], str(output))
            text = output.read_text(encoding="utf-8")
        self.assertIn("S1\tMAPPING/ALIGNING SUMMARY\tMapped reads\t95\t95.00", text)

    def test_variant_summary_counts_records_not_biological_events(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pass.vcf.gz"
            with gzip.open(path, "wt", encoding="utf-8") as handle:
                handle.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                handle.write("chr1\t1\t.\tA\tC\t.\tPASS\t.\n")
                handle.write("chr1\t2\t.\tA\tAT\t.\tPASS\t.\n")
                handle.write("chr1\t3\t.\tG\tA,T\t.\tPASS\t.\n")
            observed = vcf_summary.summarize(str(path))
        self.assertEqual(observed, {"pass_records": 3, "snv_records": 2, "indel_records": 1, "multiallelic_records": 1})

    def test_new_module_does_not_use_contrast_metadata(self):
        paths = [REPO_ROOT / "workflow/Snakefile", REPO_ROOT / "workflow/lib/postprocessing.py"]
        paths.extend((REPO_ROOT / "workflow/scripts").glob("*cfdna*"))
        paths.extend((REPO_ROOT / "workflow/scripts").glob("*dragen_metrics*"))
        paths.extend((REPO_ROOT / "workflow/scripts").glob("*vcf*"))
        for path in paths:
            self.assertNotIn("contrast.csv", path.read_text(encoding="utf-8"), str(path))


if __name__ == "__main__":
    unittest.main()
