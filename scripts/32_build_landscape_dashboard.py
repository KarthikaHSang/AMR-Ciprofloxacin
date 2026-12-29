import csv
import json
import argparse
import hashlib
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"

GENES = ["gyrA", "gyrB", "parC", "parE"]

def read(name):
    with (TABLES / name).open(
        newline="", encoding="utf-8"
    ) as f:
        return list(csv.DictReader(f))

def build(output):

    report = json.loads(
        (ROOT / "build/amr_release/validation_report.json")
        .read_text()
    )

    assert report["status"] == "PASS"

    isolates = read(
        "pilot_20_four_gene_integrated_isolate_summary.csv"
    )

    variants = read(
        "pilot_20_four_gene_amino_acid_variants.csv"
    )

    assessments = read(
        "pilot_20_four_gene_integrated_gene_assessments.csv"
    )

    assert len(isolates) == 20
    assert len(variants) == 100
    assert len(assessments) == 80

    assert dict(Counter(
        r["gene"] for r in variants
    )) == report["gene_substitution_counts"]

    audit = {
        "original_records": 16789,
        "unique_genome_ids": 11827,
        "retained_records": 16302,
        "excluded_records": 487,
        "missing_phenotype_records": 7351,
        "susceptible_records": 6655,
        "resistant_records": 2635,
        "intermediate_records": 148
    }

    with (TABLES / "phenotype_audit_summary.csv").open(
        newline="", encoding="utf-8"
    ) as f:
        audit_rows = list(csv.reader(f))

    for key, value in audit.items():
        matches = [r for r in audit_rows if key in r]

        assert len(matches) == 1, key

        assert any(
            c.strip().replace(",", "") in {
                str(value), str(float(value))
            }
            for c in matches[0]
        ), key

    assert audit["original_records"] == (
        audit["retained_records"] +
        audit["excluded_records"]
    )

    payload = {
        "audit": audit,
        "genes": GENES,
        "isolates": [
            {
                "id": r["genome_id"],
                "phenotype": r["phenotype"],
                "qrdr": int(float(
                    r["recalculated_QRDR_substitutions"]
                ))
            }
            for r in isolates
        ],
        "variants": [
            {
                "id": r["genome_id"],
                "gene": r["gene"],
                "phenotype": r["phenotype"]
            }
            for r in variants
        ],
        "assessments": [
            {
                "id": r["genome_id"],
                "gene": r["gene"],
                "count": (
                    None if
                    r["assessment_status"] ==
                    "partial_sequence_not_assessed"
                    else int(float(r["substitution_count"]))
                )
            }
            for r in assessments
        ]
    }

    assert sum(
        r["count"] is None
        for r in payload["assessments"]
    ) == 12

    assert sum(
        r["count"] or 0
        for r in payload["assessments"]
    ) == 100

    template = (
        ROOT / "dashboard/landscape.template.html"
    ).read_text()

    encoded = json.dumps(
        payload, separators=(",", ":")
    ).replace("<", "\\u003c")

    assert template.count("__AMR_DATA__") == 1

    html = template.replace("__AMR_DATA__", encoded)

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html, encoding="utf-8")

    print("PASS: Source audit metrics")
    print("PASS: 20 isolates, 100 substitutions")
    print("PASS: Missing assessments preserved")
    print("PASS: Landscape dashboard generated")
    print("SHA-256:", hashlib.sha256(
        output.read_bytes()
    ).hexdigest())

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    build(parser.parse_args().output)
