from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "workflow" / "scripts"))

from validate_inputs import validate_scope  # noqa: E402


def scope_config():
    return {
        "assay": {
            "organism": "human",
            "reference_build": "GRCh38",
            "sequencing_scope": "wgs",
            "molecule": "cfdna",
            "chemistry": "illumina_5base",
        },
        "analysis": {"somatic_mode": "tumor_only"},
    }


class ScopeValidationTests(unittest.TestCase):
    def test_fixed_scope_is_accepted(self):
        validate_scope(scope_config())

    def test_exome_scope_is_rejected(self):
        config = scope_config()
        config["assay"]["sequencing_scope"] = "wes"
        with self.assertRaisesRegex(ValueError, "sequencing_scope"):
            validate_scope(config)

    def test_matched_mode_is_rejected(self):
        config = scope_config()
        config["analysis"]["somatic_mode"] = "tumor_normal"
        with self.assertRaisesRegex(ValueError, "Matched-normal"):
            validate_scope(config)


if __name__ == "__main__":
    unittest.main()
