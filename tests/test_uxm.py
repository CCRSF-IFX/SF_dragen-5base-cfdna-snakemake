from __future__ import annotations

import csv
import importlib.util
import json
import sys
import tempfile
import types
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, relative_path: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / relative_path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


uxm = load_module("uxm_config", "workflow/lib/uxm.py")
# The unit tests below exercise pure converter helpers. Production imports the
# real pysam package from workflow/envs/uxm.yaml.
sys.modules.setdefault("pysam", types.ModuleType("pysam"))
converter = load_module("dragen_bam2pat", "scripts/dragen_bam2pat.py")
output_validator = load_module(
    "validate_uxm_output", "workflow/scripts/validate_uxm_output.py"
)


def uxm_config(enabled: bool = False) -> dict:
    return {
        "uxm": {
            "enabled": enabled,
            "samples": ["sample-1"],
            "bam_inputs": {
                "bam_template": None,
                "bai_template": None,
                "overrides": {},
            },
            "converter": {
                "script": "scripts/dragen_bam2pat.py",
                "mapq": 10,
                "exclude_flags": 3844,
                "min_cpg": 1,
            },
            "software": {
                "uxm_executable": "/missing/uxm",
                "uxm_version": "0.1.0",
                "wgbs_tools_dir": "/missing/wgbs_tools",
                "wgbs_tools_version": "0.3.0",
            },
            "resources": {
                "cpg_bed": "/missing/CpG.bed.gz",
                "reference_fasta": "/missing/hg38.fa",
                "atlas": "/missing/Atlas.U250.l4.hg38.full.tsv",
            },
            "deconvolution": {
                "threads": 36,
                "read_length": 4,
                "memoization_dir": "work/uxm/memoization",
                "verbose": True,
                "force": False,
                "debug": False,
            },
        }
    }


class UxmConfigurationTests(unittest.TestCase):
    def test_disabled_module_does_not_require_site_files(self) -> None:
        uxm.validate_uxm_config(
            uxm_config(), available_samples=["sample-1"], check_paths=False
        )

    def test_unknown_sample_is_rejected(self) -> None:
        with self.assertRaisesRegex(uxm.UxmConfigError, "authoritative FASTQ manifest"):
            uxm.validate_uxm_config(
                uxm_config(), available_samples=["another-sample"], check_paths=False
            )

    def test_default_bam_uses_observed_dragen_name(self) -> None:
        bam, bai = uxm.resolve_uxm_bam(uxm_config(), "sample-1", "results")
        self.assertEqual(bam, "results/dragen/sample-1/sample-1_tumor.bam")
        self.assertEqual(bai, bam + ".bai")

    def test_deconvolution_command_is_deterministic(self) -> None:
        config = uxm_config()["uxm"]
        command = uxm.build_deconvolution_command(
            config, ["a.pat.gz", "b.pat.gz"], "result.csv", 36
        )
        self.assertIn("deconv a.pat.gz b.pat.gz", command)
        self.assertIn("--atlas /missing/Atlas.U250.l4.hg38.full.tsv", command)
        self.assertIn("--rlen 4", command)
        self.assertIn("--threads 36", command)
        self.assertNotIn("--debug", command)


class DragenBamToPatUnitTests(unittest.TestCase):
    def test_xm_states_and_pattern_gaps(self) -> None:
        self.assertEqual(converter.xm_to_state("Z"), "C")
        self.assertEqual(converter.xm_to_state("z"), "T")
        self.assertIsNone(converter.xm_to_state("H"))
        self.assertEqual(
            converter.calls_to_pattern([(12, "T"), (10, "C")]), (10, "C.T")
        )

    def test_conflicting_mate_call_is_removed(self) -> None:
        observed = converter.merge_mate_calls([(10, "C")], [(10, "T"), (11, "C")])
        self.assertEqual(observed, [(11, "C")])


class UxmOutputValidationTests(unittest.TestCase):
    def test_valid_proportions_emit_audit_json(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            input_path = Path(tmp) / "uxm.csv"
            output_path = Path(tmp) / "uxm.validation.json"
            with input_path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerows(
                    [["CellType", "sample-1"], ["Blood-T", "0.3"], ["Liver-Hep", "0.7"]]
                )
            output_validator.validate(input_path, output_path, 1e-5)
            report = json.loads(output_path.read_text())
            self.assertEqual(report["status"], "ok")
            self.assertEqual(report["sample_count"], 1)
            self.assertAlmostEqual(report["column_sums"]["sample-1"], 1.0)

    def test_invalid_sum_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            input_path = Path(tmp) / "uxm.csv"
            input_path.write_text("CellType,sample-1\nBlood-T,0.4\nLiver-Hep,0.5\n")
            with self.assertRaisesRegex(ValueError, "do not sum to 1"):
                output_validator.validate(input_path, Path(tmp) / "out.json", 1e-5)


if __name__ == "__main__":
    unittest.main()
