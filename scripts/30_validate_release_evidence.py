import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
GENES = ("gyrA", "gyrB", "parC", "parE")

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verify_manifest():
    verified = 0

    for line in (ROOT / "SHA256SUMS.txt").read_text().splitlines():
        if not line.strip():
            continue

        digest, name = line.split(maxsplit=1)
        name = name.removeprefix("*")
        path = ROOT / name

        require(path.is_file(), f"Missing source: {name}")
        require(sha256(path) == digest,
                f"Checksum mismatch: {name}")

        verified += 1

    return verified

def validate(output_dir):

    verified = verify_manifest()

    isolates = read(TABLES /
        "pilot_20_four_gene_integrated_isolate_summary.csv")

    variants = read(TABLES /
        "pilot_20_four_gene_amino_acid_variants.csv")

    assessments = read(TABLES /
        "pilot_20_four_gene_integrated_gene_assessments.csv")

    st73 = read(ROOT / "investigations" /
        "phase2_discordant" / "st73_integrated_evidence.csv")

    ids = {r["genome_id"] for r in isolates}

    labels = {
        r["genome_id"]: r["phenotype"]
        for r in isolates
    }

    require(len(isolates) == len(ids) == 20,
            "Incorrect isolate population")

    require(Counter(labels.values()) ==
            {"resistant": 10, "susceptible": 10},
            "Unexpected phenotype distribution")

    require(len(variants) == 100,
            "Unexpected substitution total")

    keys = {
        (r["genome_id"], r["gene"],
         r["reference_position"])
        for r in variants
    }

    require(len(keys) == len(variants),
            "Duplicate substitution observations")

    require(all(
        r["genome_id"] in ids
        and r["gene"] in GENES
        and r["phenotype"] == labels[r["genome_id"]]
        for r in variants
    ), "Variant membership mismatch")

    counts = Counter(
        (r["genome_id"], r["gene"])
        for r in variants
    )

    gene_totals = Counter(r["gene"] for r in variants)

    require(gene_totals == {
        "gyrA": 42, "gyrB": 17,
        "parC": 36, "parE": 5
    }, "Gene count mismatch")

    require(len(assessments) == 80,
            "Incorrect assessment total")

    require({
        (r["genome_id"], r["gene"])
        for r in assessments
    } == {
        (gid, gene)
        for gid in ids for gene in GENES
    }, "Incomplete or duplicated assessments")

    validated = 0
    partial = 0

    for r in assessments:

        key = (r["genome_id"], r["gene"])

        require(r["phenotype"] == labels[key[0]],
                f"Phenotype mismatch: {key}")

        if r["assessment_status"] == \
                "partial_sequence_not_assessed":

            partial += 1

            require(not r["substitution_count"].strip(),
                    f"Partial sequence assigned count: {key}")

            require(counts[key] == 0,
                    f"Unexpected observation: {key}")

        else:

            validated += 1

            require(r["translation_status"] ==
                    "validated_translation",
                    f"Translation mismatch: {key}")

            require(float(r["substitution_count"]) ==
                    counts[key],
                    f"Substitution mismatch: {key}")

    require((validated, partial) == (68, 12),
            "Translation totals mismatch")

    corrected = []
    legacy_total = 0
    observed_total = 0
    changed = 0

    for original in isolates:

        row = dict(original)
        gid = row["genome_id"]

        legacy = int(float(row.pop("total_substitutions")))

        observed = sum(
            counts[(gid, gene)] for gene in GENES
        )

        row["legacy_total_substitutions"] = legacy
        row["observed_four_gene_substitutions"] = observed
        row["substitution_count_difference"] = observed - legacy

        legacy_total += legacy
        observed_total += observed
        changed += int(legacy != observed)

        corrected.append(row)

    require(
        (legacy_total, observed_total, changed) ==
        (78, 100, 18),
        "Reconciliation mismatch"
    )

    positive = sum(
        r["observed_four_gene_substitutions"] > 0
        for r in corrected
    )

    require(positive == 18,
            "Substitution-positive count mismatch")

    qrdr = Counter(
        r["phenotype"] for r in isolates
        if float(r["recalculated_QRDR_substitutions"]) > 0
    )

    require(qrdr == {"resistant": 8},
            "QRDR summary mismatch")

    require(len(st73) == 4 and
            len({r["genome_id"] for r in st73}) == 4,
            "ST73 cohort mismatch")

    for r in st73:

        gid = r["genome_id"]

        require(gid in ids, "Unknown ST73 isolate")

        require(sum(counts[(gid, g)] for g in GENES)
                == int(r["four_gene_variant_count"]) == 4,
                f"ST73 substitution mismatch: {gid}")

    output_dir.mkdir(parents=True, exist_ok=True)

    summary = output_dir / "reconciled_isolate_summary.csv"

    buffer = io.StringIO(newline="")

    writer = csv.DictWriter(
        buffer, fieldnames=list(corrected[0])
    )

    writer.writeheader()
    writer.writerows(corrected)

    summary.write_bytes(
        buffer.getvalue().encode("utf-8")
    )

    report = {
        "status": "PASS",
        "scope": "published_evidence_validation",
        "full_raw_data_reproduction": False,
        "verified_source_files": verified,
        "pilot_isolates": len(ids),
        "gene_assessments": len(assessments),
        "validated_translations": validated,
        "partial_sequences_not_assessed": partial,
        "legacy_substitutions": legacy_total,
        "observed_substitutions": observed_total,
        "reconciled_isolates": changed,
        "substitution_positive_isolates": positive,
        "gene_substitution_counts": dict(gene_totals),
        "qrdr_positive_resistant": qrdr["resistant"],
        "qrdr_positive_susceptible": qrdr["susceptible"],
        "st73_isolates": len(st73),
        "st73_evidence": "PASS",
        "reconciled_summary_sha256": sha256(summary)
    }

    report_path = output_dir / "validation_report.json"

    report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )

    print(json.dumps(report, indent=2))
    print("RELEASE EVIDENCE VALIDATION PASSED")

if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--output-dir", required=True, type=Path
    )

    args = parser.parse_args()
    validate(args.output_dir)
