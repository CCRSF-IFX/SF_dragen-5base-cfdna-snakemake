"""Exercise the public workflow entry point with generated synthetic inputs."""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    with tempfile.TemporaryDirectory(prefix="cfdna-dag-smoke-") as directory:
        root = Path(directory)
        shutil.copytree(repo / "workflow", root / "workflow", ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(repo / "profiles" / "local", root / "profiles" / "local")
        (root / "config").mkdir()
        config = yaml.safe_load((repo / "config" / "config.example.yaml").read_text())
        if config["execution"]["enable_dragen"] is not False or any(
            config[module]["enabled"] is not False
            for module in ("fragmentomics", "postprocessing", "uxm", "delivery")
        ):
            raise AssertionError("The committed example must leave execution and optional modules disabled")
        config["project"].update(outdir="results", logdir="logs", workdir="work")
        config["samples"]["fastq_list"] = "config/samples.example.csv"
        config["dragen"]["executable"] = "/bin/false"
        config["dragen"]["intermediate_dir"] = str(root / "intermediate")
        (root / "config" / "config.example.yaml").write_text(yaml.safe_dump(config))
        sample = "example_sample"
        with (root / "config" / "samples.example.csv").open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["RGID", "RGSM", "RGLB", "RGPL", "Lane", "Read1File", "Read2File"])
            for i, name in enumerate((sample, "unselected_sample"), start=1):
                reads = [f"{name}_R{rank}.fastq.gz" for rank in (1, 2)]
                for rank, read in enumerate(reads, start=1):
                    with gzip.open(root / "config" / read, "wt") as fastq:
                        fastq.write(f"@synthetic{i}/{rank}\nACGT\n+\nIIII\n")
                writer.writerow([f"synthetic_rg{i}", name, "WGS", "Illumina", 1, *reads])

        def run(*args: str) -> str:
            completed = subprocess.run(
                [sys.executable, "-m", "snakemake", "--snakefile", "workflow/Snakefile",
                 "--profile", "profiles/local", "--resources", "dragen=1", *args],
                cwd=root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                timeout=120, check=False,
            )
            if completed.returncode != 0:
                raise RuntimeError(completed.stdout)
            return completed.stdout

        # The default target executes only validation. DRAGEN remains disabled
        # and all optional modules keep the committed example's false settings.
        run()
        validation_dir = root / "results" / "validation"
        report = json.loads((validation_dir / "inputs.ok.json").read_text())
        if report.get("status") != "ok" or report.get("samples") != [sample, "unselected_sample"]:
            raise AssertionError("Synthetic input validation did not report both expected samples")
        if {path.name for path in (root / "results").iterdir()} != {"validation"}:
            raise AssertionError("Default workflow wrote results outside input validation")

        # Only inspect the selected sample command. There is no DRAGEN
        # appliance, reference, scheduler, or delivery service in this test.
        output = run("--dry-run", "--printshellcmds", "dragen_test")
        if not re.search(r"^dragen_5base_cfdna\s+1\s*$", output, re.MULTILINE):
            raise AssertionError(f"Expected exactly one DRAGEN job in dry-run:\n{output}")
        if f"--tumor-fastq-list-sample-id {sample}" not in output or "unselected_sample" in output:
            raise AssertionError(f"Dry-run did not select exactly {sample}:\n{output}")
        if 'if [[ false != "true" ]]' not in output:
            raise AssertionError("Expected to see the disabled-execution guard in the command")
        if (root / "results" / "dragen").exists():
            raise AssertionError("The dry-run unexpectedly created DRAGEN outputs")
    print("PASS: synthetic default validation and one-sample DRAGEN command dry-run")


if __name__ == "__main__":
    main()
