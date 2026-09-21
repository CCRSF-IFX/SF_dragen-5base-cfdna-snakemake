from __future__ import annotations

import gzip
import importlib.util
import itertools
import math
import statistics
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]


def load_module(name: str, relative_path: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / relative_path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


fragmentomics = load_module("fragmentomics", "workflow/lib/fragmentomics.py")
fragment_length = load_module(
    "summarize_fragment_length", "workflow/scripts/summarize_fragment_length.py"
)
delfi_summary = load_module("summarize_delfi", "workflow/scripts/summarize_delfi.py")
motif_summary = load_module("summarize_motifs", "workflow/scripts/summarize_motifs.py")


def fragmentomics_config(enabled: bool, resource_root: str = "/definitely/missing") -> dict:
    return {
        "fragmentomics": {
            "enabled": enabled,
            "software": {"executable": "finaletoolkit", "version": "1.1.0"},
            "min_fragment_length": 30,
            "max_fragment_length": 500,
            "fragment_length": {"enabled": True, "min_mapq": 30, "bin_size": 1},
            "delfi": {
                "enabled": True,
                "min_mapq": 30,
                "bin_size": 100000,
                "merge_size": 5000000,
                "gc_correct": True,
                "merge_bins": True,
                "remove_nocov": False,
                "short_min": 100,
                "short_max": 150,
                "long_min": 151,
                "long_max": 220,
            },
            "end_motifs": {
                "enabled": True,
                "min_mapq": 20,
                "kmer_length": 4,
                "min_length": 50,
            },
            "wps": {
                "enabled": True,
                "min_mapq": 30,
                "min_length": 120,
                "max_length": 180,
                "window_size": 120,
                "interval_size": 5000,
            },
            "bam_inputs": {
                "bam_template": None,
                "bai_template": None,
                "overrides": {},
            },
            "resources": {
                "reference_fasta": f"{resource_root}/reference.fa",
                "reference_2bit": None,
                "chrom_sizes": f"{resource_root}/chrom.sizes",
                "autosome_chrom_sizes": f"{resource_root}/autosomes.sizes",
                "delfi_bins": f"{resource_root}/bins.bed",
                "blacklist": f"{resource_root}/blacklist.bed.gz",
                "gap": "GRCh38",
                "tss_bed": f"{resource_root}/tss.bed",
            },
        }
    }


class FragmentLengthSummaryTests(unittest.TestCase):
    def test_known_histogram(self) -> None:
        values = [90, 100, 100, 120, 150, 151, 151, 180, 220, 220]
        counts = {value: values.count(value) for value in set(values)}
        observed = fragment_length.summarize(counts)
        self.assertEqual(observed["total_usable_fragments"], 10)
        self.assertAlmostEqual(observed["mean_fragment_length_bp"], 148.2)
        self.assertAlmostEqual(observed["median_fragment_length_bp"], 150.5)
        self.assertEqual(observed["mode_fragment_length_bp"], 100)
        self.assertAlmostEqual(
            observed["fragment_length_sd_bp"], statistics.pstdev(values)
        )
        self.assertAlmostEqual(observed["fragment_length_q1_bp"], 105.0)
        self.assertAlmostEqual(observed["fragment_length_q3_bp"], 172.75)
        self.assertAlmostEqual(observed["fragment_length_iqr_bp"], 67.75)
        self.assertAlmostEqual(observed["fraction_lt_100bp"], 0.1)
        self.assertAlmostEqual(observed["fraction_lt_120bp"], 0.3)
        self.assertAlmostEqual(observed["fraction_lt_150bp"], 0.4)
        self.assertAlmostEqual(observed["fraction_90_150bp"], 0.5)
        self.assertAlmostEqual(observed["fraction_151_220bp"], 0.5)
        self.assertAlmostEqual(
            observed["short_long_ratio_90_150_over_151_220"], 1.0
        )
        self.assertEqual(observed["dominant_mono_nucleosome_peak_bp"], 151)

    def test_reads_finaletoolkit_one_bp_table(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "hist.tsv.gz"
            with gzip.open(path, "wt") as handle:
                handle.write("min\tmax\tcount\n90\t90\t2\n100\t100\t1\n")
            self.assertEqual(fragment_length.read_histogram(path), {90: 2, 100: 1})


class DelfiSummaryTests(unittest.TestCase):
    def test_known_regions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "delfi.bed.gz"
            with gzip.open(path, "wt") as handle:
                handle.write("#contig\tstart\tstop\tnum_frags\tratio\tratio_corrected\n")
                handle.write("chr1\t0\t100\t10\t0.9\t1\n")
                handle.write("chr1\t100\t200\t20\t1.9\t2\n")
                handle.write("chr1\t200\t300\t30\t2.9\t3\n")
                handle.write("chr1\t300\t400\t0\t4\tnan\n")
            observed = delfi_summary.summarize_delfi(path)
        self.assertAlmostEqual(observed["delfi_mean_short_long_ratio"], 2.0)
        self.assertAlmostEqual(observed["delfi_median_short_long_ratio"], 2.0)
        self.assertAlmostEqual(observed["delfi_ratio_sd"], math.sqrt(2 / 3))
        self.assertAlmostEqual(observed["delfi_ratio_q1"], 1.5)
        self.assertAlmostEqual(observed["delfi_ratio_q3"], 2.5)
        self.assertAlmostEqual(observed["delfi_ratio_iqr"], 1.0)
        self.assertEqual(observed["delfi_total_fragments_represented"], 60)
        self.assertEqual(observed["delfi_usable_windows"], 3)
        self.assertEqual(observed["delfi_total_windows"], 4)
        self.assertAlmostEqual(observed["delfi_fraction_usable_windows"], 0.75)


class MotifSummaryTests(unittest.TestCase):
    def test_all_256_motifs_and_headline_values(self) -> None:
        motifs = {
            "".join(kmer): 0.001
            for kmer in itertools.product("ACGT", repeat=4)
        }
        motifs["AAAA"] = 0.30
        motifs["CCCA"] = 0.02
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "motifs.tsv"
            path.write_text(
                "".join(f"{motif}\t{value}\n" for motif, value in motifs.items())
            )
            observed = motif_summary.summarize_motifs(
                motif_summary.read_motifs(path), 0.8125
            )
        self.assertEqual(observed["motif_diversity_score"], 0.8125)
        self.assertEqual(observed["top_end_motif"], "AAAA")
        self.assertEqual(observed["top_end_motif_frequency"], 0.30)
        self.assertEqual(observed["ccca_end_motif_frequency"], 0.02)


class FragmentomicsConfigurationTests(unittest.TestCase):
    def test_default_bam_uses_posix_workflow_path(self) -> None:
        bam, bai = fragmentomics.resolve_fragmentomics_bam(
            fragmentomics_config(False), "sample-1", "results"
        )
        self.assertEqual(bam, "results/dragen/sample-1/sample-1_tumor.bam")
        self.assertEqual(bai, bam + ".bai")

    def test_disabled_module_does_not_require_existing_resources(self) -> None:
        fragmentomics.validate_fragmentomics_config(fragmentomics_config(False))

    def test_enabled_module_reports_missing_resources(self) -> None:
        with self.assertRaisesRegex(
            fragmentomics.FragmentomicsConfigError,
            "Missing required fragmentomics resource file",
        ):
            fragmentomics.validate_fragmentomics_config(fragmentomics_config(True))

    def test_delfi_grch38_command_disables_hg19_nocov_filter(self) -> None:
        config = fragmentomics_config(False)["fragmentomics"]
        command = fragmentomics.build_delfi_command(
            config, bam="sample.bam", output="delfi.bed.gz", threads=4
        )
        self.assertIn("--no-remove-nocov", command)
        self.assertIn("--merge-size 5000000", command)

    def test_fragmentomics_module_never_uses_contrast(self) -> None:
        paths = [
            REPO_ROOT / "workflow/Snakefile",
            REPO_ROOT / "workflow/lib/fragmentomics.py",
            *sorted((REPO_ROOT / "workflow/scripts").glob("*fragment*.py")),
            REPO_ROOT / "workflow/scripts/summarize_delfi.py",
            REPO_ROOT / "workflow/scripts/summarize_motifs.py",
        ]
        for path in paths:
            self.assertNotIn("contrast.csv", path.read_text(), str(path))


if __name__ == "__main__":
    unittest.main()
