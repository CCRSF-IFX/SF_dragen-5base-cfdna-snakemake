from __future__ import annotations

import json
import sys
from pathlib import Path

# Make workflow/lib importable when this script is called outside Snakemake too.
WORKFLOW_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(WORKFLOW_DIR / "lib"))

from samples import ManifestError, load_fastq_list  # noqa: E402
from fragmentomics import validate_fragmentomics_config  # noqa: E402
from postprocessing import validate_postprocessing_config  # noqa: E402
from uxm import validate_uxm_config  # noqa: E402


def validate_scope(config: dict) -> None:
    expected = {
        ("assay", "organism"): "human",
        ("assay", "sequencing_scope"): "wgs",
        ("assay", "chemistry"): "illumina_5base",
        ("assay", "reference_build"): "GRCh38",
        ("assay", "molecule"): "cfdna",
    }
    errors = []
    for (section, key), value in expected.items():
        observed = config.get(section, {}).get(key)
        if observed != value:
            errors.append(
                f"{section}.{key} must be {value!r} for this pipeline; got {observed!r}"
            )

    mode = config.get("analysis", {}).get("somatic_mode")
    if mode not in {"tumor_only", "disabled"}:
        errors.append(
            "analysis.somatic_mode must be 'tumor_only' or 'disabled'. "
            "Matched-normal analysis is intentionally outside the current core workflow."
        )

    if errors:
        raise ValueError("Invalid project configuration:\n  - " + "\n  - ".join(errors))

    if "fragmentomics" in config:
        validate_fragmentomics_config(
            config,
            base_dir=WORKFLOW_DIR.parent,
            check_paths=bool(config["fragmentomics"].get("enabled", False)),
        )
    if "uxm" in config:
        validate_uxm_config(
            config,
            base_dir=WORKFLOW_DIR.parent,
            check_paths=bool(config["uxm"].get("enabled", False)),
        )
    if "postprocessing" in config:
        validate_postprocessing_config(
            config,
            base_dir=WORKFLOW_DIR.parent,
            check_paths=False,
        )
def validate(config: dict, manifest: str | Path, output: str | Path) -> None:
    validate_scope(config)
    samples, rows_by_sample = load_fastq_list(manifest, check_files=True)

    report = {
        "status": "ok",
        "manifest": str(Path(manifest).resolve(strict=False)),
        "sample_count": len(samples),
        "fastq_row_count": sum(len(rows) for rows in rows_by_sample.values()),
        "samples": samples,
        "scope": {
            "organism": "human",
            "reference_build": "GRCh38",
            "sequencing_scope": "wgs",
            "molecule": "cfdna",
            "chemistry": "illumina_5base",
            "somatic_mode": config["analysis"]["somatic_mode"],
        },
    }

    output_path = Path(output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(
            "Usage: validate_inputs.py CONFIG_JSON FASTQ_LIST OUTPUT_JSON\n"
            "This CLI form is mainly for unit/integration testing; Snakemake calls validate() directly."
        )
    config = json.loads(Path(sys.argv[1]).read_text())
    validate(config, sys.argv[2], sys.argv[3])
