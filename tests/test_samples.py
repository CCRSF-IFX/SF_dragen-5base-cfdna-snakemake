from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "workflow" / "lib"))

from samples import ManifestError, load_fastq_list, write_sample_fastq_list  # noqa: E402

HEADER = ["RGID", "RGSM", "RGLB", "RGPL", "Lane", "Read1File", "Read2File"]


class FastqListTests(unittest.TestCase):
    def write_manifest(self, directory: Path, rows):
        path = directory / "fastq_list.csv"
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(HEADER)
            writer.writerows(rows)
        return path

    def test_multiple_lanes_are_one_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows = [
                ["rg1", "sampleA", "WGS", "Illumina", "1", "a1_R1.fq.gz", "a1_R2.fq.gz"],
                ["rg2", "sampleA", "WGS", "Illumina", "2", "a2_R1.fq.gz", "a2_R2.fq.gz"],
                ["rg3", "sampleB", "WGS", "Illumina", "1", "b_R1.fq.gz", "b_R2.fq.gz"],
            ]
            manifest = self.write_manifest(root, rows)
            samples, by_sample = load_fastq_list(manifest)
            self.assertEqual(samples, ["sampleA", "sampleB"])
            self.assertEqual(len(by_sample["sampleA"]), 2)

            source_before = manifest.read_bytes()
            sample_manifest = root / "generated" / "sampleA.csv"
            write_sample_fastq_list("sampleA", by_sample, sample_manifest)
            self.assertEqual(manifest.read_bytes(), source_before)

            with sample_manifest.open(newline="") as handle:
                generated = list(csv.reader(handle))
            self.assertEqual(generated[0], HEADER)
            self.assertEqual([row[1] for row in generated[1:]], ["sampleA", "sampleA"])
            self.assertEqual([row[4] for row in generated[1:]], ["1", "2"])
            self.assertEqual(generated[1][5], str((root / "a1_R1.fq.gz").resolve()))
            self.assertEqual(generated[2][6], str((root / "a2_R2.fq.gz").resolve()))

            with self.assertRaisesRegex(ManifestError, "not present"):
                write_sample_fastq_list("missing", by_sample, root / "missing.csv")

    def test_missing_fastq_is_detected_when_requested(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = self.write_manifest(
                root,
                [["rg1", "sampleA", "WGS", "Illumina", "1", "missing_R1.fq.gz", "missing_R2.fq.gz"]],
            )
            with self.assertRaises(ManifestError) as raised:
                load_fastq_list(manifest, check_files=True)
            message = str(raised.exception)
            self.assertIn("line 2: R1 FASTQ does not exist", message)
            self.assertIn("missing_R1.fq.gz", message)
            self.assertIn("line 2: R2 FASTQ does not exist", message)
            self.assertIn("missing_R2.fq.gz", message)

    def test_non_illumina_platform_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = self.write_manifest(
                root,
                [["rg1", "sampleA", "WGS", "ONT", "1", "a_R1.fq.gz", "a_R2.fq.gz"]],
            )
            with self.assertRaises(ManifestError):
                load_fastq_list(manifest)


if __name__ == "__main__":
    unittest.main()
