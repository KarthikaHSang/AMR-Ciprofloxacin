import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import shutil
import tempfile
import unittest

from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]

spec = importlib.util.spec_from_file_location(
    "validator",
    ROOT / "scripts/30_validate_release_evidence.py"
)

validator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(validator)

EXPECTED_SHA = (
    "c9c0bc5f9ed29c7ab903231adbdd8f086"
    "fa96932f3e705b3f1c55d62d8d77fb3"
)

class ReleaseEvidenceTests(unittest.TestCase):

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)

        self.root = Path(self.temp.name)
        self.tables = self.root / "results/tables"

        manifest = ROOT / "SHA256SUMS.txt"

        shutil.copy2(
            manifest, self.root / "SHA256SUMS.txt"
        )

        for line in manifest.read_text().splitlines():
            if not line.strip():
                continue

            name = line.split(maxsplit=1)[1].removeprefix("*")
            target = self.root / name
            target.parent.mkdir(parents=True, exist_ok=True)

            shutil.copy2(ROOT / name, target)

        patcher = patch.multiple(
            validator,
            ROOT=self.root,
            TABLES=self.tables
        )

        patcher.start()
        self.addCleanup(patcher.stop)

    def run_validation(self, name="output"):
        output = self.root / name

        with contextlib.redirect_stdout(io.StringIO()):
            validator.validate(output)

        return output

    def rewrite_table(self, path, rows):
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f, fieldnames=list(rows[0])
            )
            writer.writeheader()
            writer.writerows(rows)

        name = path.relative_to(self.root).as_posix()
        digest = hashlib.sha256(path.read_bytes()).hexdigest()

        manifest = self.root / "SHA256SUMS.txt"
        updated = []

        for line in manifest.read_text().splitlines():
            if not line.strip():
                continue

            old_name = line.split(maxsplit=1)[1].removeprefix("*")

            if old_name == name:
                line = f"{digest}  {name}"

            updated.append(line)

        manifest.write_text("\n".join(updated) + "\n")

    def test_validated_results(self):
        output = self.run_validation()

        report = json.loads(
            (output / "validation_report.json").read_text()
        )

        self.assertEqual(report["status"], "PASS")
        self.assertEqual(report["verified_source_files"], 67)
        self.assertEqual(report["pilot_isolates"], 20)
        self.assertEqual(report["gene_assessments"], 80)
        self.assertEqual(report["validated_translations"], 68)
        self.assertEqual(report["partial_sequences_not_assessed"], 12)
        self.assertEqual(report["legacy_substitutions"], 78)
        self.assertEqual(report["observed_substitutions"], 100)
        self.assertEqual(report["reconciled_isolates"], 18)
        self.assertEqual(report["qrdr_positive_resistant"], 8)
        self.assertEqual(report["qrdr_positive_susceptible"], 0)
        self.assertEqual(report["st73_evidence"], "PASS")
        self.assertFalse(report["full_raw_data_reproduction"])
        self.assertEqual(
            report["reconciled_summary_sha256"], EXPECTED_SHA
        )

    def test_deterministic_outputs(self):
        first = self.run_validation("first")
        second = self.run_validation("second")

        for name in (
            "validation_report.json",
            "reconciled_isolate_summary.csv"
        ):
            self.assertEqual(
                (first / name).read_bytes(),
                (second / name).read_bytes()
            )

    def test_corrupted_evidence_rejected(self):
        path = self.tables / (
            "pilot_20_four_gene_amino_acid_variants.csv"
        )

        path.write_bytes(path.read_bytes() + b"\n")

        with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
            validator.verify_manifest()

    def test_duplicate_observations_rejected(self):
        path = self.tables / (
            "pilot_20_four_gene_amino_acid_variants.csv"
        )

        rows = validator.read(path)
        rows[-1] = dict(rows[0])
        self.rewrite_table(path, rows)

        with self.assertRaisesRegex(ValueError, "Duplicate"):
            self.run_validation()

    def test_partial_sequence_not_zero(self):
        path = self.tables / (
            "pilot_20_four_gene_integrated_gene_assessments.csv"
        )

        rows = validator.read(path)

        row = next(
            r for r in rows
            if r["assessment_status"] ==
                "partial_sequence_not_assessed"
        )

        row["substitution_count"] = "0"
        self.rewrite_table(path, rows)

        with self.assertRaisesRegex(
            ValueError, "Partial sequence assigned count"
        ):
            self.run_validation()

if __name__ == "__main__":
    unittest.main()
