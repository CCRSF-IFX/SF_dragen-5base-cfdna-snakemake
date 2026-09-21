from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "workflow" / "lib"))

from dragen import DragenConfigError, build_dragen_args, build_dragen_command  # noqa: E402


def example_config():
    return {
        "analysis": {
            "somatic_mode": "tumor_only",
            "methylation": True,
            "small_variants": True,
            "cnv": True,
            "sv": True,
            "annotation": True,
        },
        "dragen": {
            "version": "4.5.4",
            "executable": "/opt/dragen/4.5.4/bin/dragen",
            "reference_dir": "/references/GRCh38-linear-5base",
        },
        "resources": {
            "snv_systematic_noise": "/resources/snv.bed.gz",
            "sv_systematic_noise": "/resources/sv.bedpe.gz",
            "cnv_population_b_allele_vcf": "/resources/pop.vcf.gz",
            "variant_annotation_data": "/resources/nirvana",
        },
    }


class DragenCommandTests(unittest.TestCase):
    def build(self, config=None):
        return build_dragen_args(
            config or example_config(),
            sample="sample A",
            fastq_list="work/sample A.csv",
            output_dir="results/sample A",
            intermediate_dir="/staging/sample A",
        )

    def test_full_5base_tumor_only_wgs_command(self):
        args = self.build()
        paired_options = {
            "--ref-dir": "/references/GRCh38-linear-5base",
            "--tumor-fastq-list": "work/sample A.csv",
            "--tumor-fastq-list-sample-id": "sample A",
            "--enable-map-align": "true",
            "--enable-map-align-output": "true",
            "--enable-sort": "true",
            "--enable-duplicate-marking": "true",
            "--methylation-conversion": "illumina",
            "--methylation-generate-cytosine-report": "true",
            "--methylation-compress-cx-report": "true",
            "--mbias-report-include-overlaps": "false",
            "--enable-variant-caller": "true",
            "--vc-systematic-noise": "/resources/snv.bed.gz",
            "--enable-cnv": "true",
            "--cnv-population-b-allele-vcf": "/resources/pop.vcf.gz",
            "--cnv-enable-self-normalization": "true",
            "--enable-sv": "true",
            "--sv-systematic-noise": "/resources/sv.bedpe.gz",
            "--variant-annotation-data": "/resources/nirvana",
            "--vc-enable-germline-tagging": "true",
        }
        for option, expected in paired_options.items():
            index = args.index(option)
            self.assertEqual(args[index + 1], expected)

        command = build_dragen_command(
            example_config(),
            sample="sample A",
            fastq_list="work/sample A.csv",
            output_dir="results/sample A",
            intermediate_dir="/staging/sample A",
        )
        self.assertIn("'sample A'", command)
        self.assertNotIn("--fastq-list", args)
        self.assertNotIn("--panel-of-normals", args)
        self.assertNotIn("--cosmic", args)
        self.assertNotIn("--vc-target-bed", args)
        self.assertNotIn("--umi-enable", args)

    def test_disabled_callers_do_not_emit_options(self):
        config = example_config()
        config["analysis"].update(
            methylation=False,
            small_variants=False,
            cnv=False,
            sv=False,
            annotation=False,
        )
        args = self.build(config)
        self.assertNotIn("--methylation-conversion", args)
        self.assertNotIn("--umi-enable", args)
        self.assertNotIn("--enable-variant-caller", args)
        self.assertNotIn("--enable-cnv", args)
        self.assertNotIn("--enable-sv", args)
        self.assertNotIn("--enable-variant-annotation", args)

    def test_production_command_is_non_umi_with_duplicate_marking(self):
        args = self.build()
        index = args.index("--enable-duplicate-marking")
        self.assertEqual(args[index + 1], "true")
        self.assertNotIn("--umi-enable", args)

    def test_annotation_disable_also_disables_germline_tagging(self):
        config = example_config()
        config["analysis"]["annotation"] = False
        args = self.build(config)
        self.assertIn("--enable-variant-caller", args)
        self.assertNotIn("--enable-variant-annotation", args)
        self.assertNotIn("--vc-enable-germline-tagging", args)

    def test_rejects_wrong_dragen_version(self):
        config = example_config()
        config["dragen"]["version"] = "4.3.13"
        with self.assertRaisesRegex(DragenConfigError, "must be '4.5.4'"):
            self.build(config)


if __name__ == "__main__":
    unittest.main()
