from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BASE = Path(__file__).resolve().parents[1]

INPUT_FASTA = BASE / "data/processed/pilot_20_four_gene_candidates.fasta"
INPUT_AUDIT = BASE / "results/tables/pilot_20_four_gene_extraction_audit.csv"

OUTPUT_DIR = BASE / "data/processed"
TABLE_DIR = BASE / "results/tables"

PROTEIN_FASTA = OUTPUT_DIR / "pilot_20_four_gene_validated_proteins.fasta"
TRANSLATION_AUDIT = TABLE_DIR / "pilot_20_four_gene_translation_audit.csv"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

dna_records = SeqIO.to_dict(SeqIO.parse(INPUT_FASTA, "fasta"))
extraction_audit = pd.read_csv(INPUT_AUDIT, dtype={"genome_id": str})

if len(dna_records) != 80:
    raise ValueError(f"Expected 80 DNA records, found {len(dna_records)}")

proteins = []
audit = []

for _, row in extraction_audit.iterrows():
    record_id = (
        f"{row['genome_id']}_{row['gene']}_{row['phenotype']}"
    )

    result = {
        "genome_id": row["genome_id"],
        "phenotype": row["phenotype"],
        "gene": row["gene"],
        "dna_length_bp": row["observed_length_bp"],
        "candidate_status": row["status"],
        "ambiguous_base_count": "",
        "translated_length_including_stop": "",
        "protein_length_excluding_stop": "",
        "terminal_stop": "",
        "internal_stop_count": "",
        "translation_status": ""
    }

    if row["status"] == "partial_candidate":
        result["translation_status"] = "excluded_partial_sequence"
        audit.append(result)
        continue

    try:
        if record_id not in dna_records:
            raise ValueError(f"Sequence not found: {record_id}")

        dna = dna_records[record_id].seq
        dna_string = str(dna).upper()

        ambiguous_count = sum(
            base not in "ACGT" for base in dna_string
        )

        result["ambiguous_base_count"] = ambiguous_count

        if len(dna) % 3 != 0:
            raise ValueError("DNA length is not divisible by three")

        if ambiguous_count > 0:
            raise ValueError("Ambiguous DNA bases detected")

        protein = dna.translate(table=11)
        protein_string = str(protein)

        terminal_stop = protein_string.endswith("*")
        internal_stops = protein_string[:-1].count("*") if terminal_stop else protein_string.count("*")

        result["translated_length_including_stop"] = len(protein)
        result["terminal_stop"] = terminal_stop
        result["internal_stop_count"] = internal_stops

        if terminal_stop:
            result["protein_length_excluding_stop"] = len(protein) - 1

        if not terminal_stop:
            result["translation_status"] = "failed_no_terminal_stop"

        elif internal_stops > 0:
            result["translation_status"] = "failed_internal_stop"

        else:
            result["translation_status"] = "validated_translation"

            protein_record = SeqRecord(
                protein[:-1],
                id=record_id,
                description=(
                    f"gene={row['gene']} "
                    f"genome={row['genome_id']} "
                    f"phenotype={row['phenotype']}"
                )
            )

            proteins.append(protein_record)

    except Exception as error:
        result["translation_status"] = f"failed: {error}"

    audit.append(result)

audit_df = pd.DataFrame(audit)
audit_df.to_csv(TRANSLATION_AUDIT, index=False)

SeqIO.write(proteins, PROTEIN_FASTA, "fasta")

print("FOUR-GENE TRANSLATION VALIDATION")
print("================================")
print("DNA candidates:", len(dna_records))
print("Validated protein sequences:", len(proteins))

print("\nTranslation status:")
print(audit_df["translation_status"].value_counts().to_string())

print("\nValidated proteins by gene:")
print(
    audit_df[audit_df["translation_status"] == "validated_translation"]
    ["gene"].value_counts().sort_index().to_string()
)

print("\nProtein lengths by gene:")
print(
    audit_df[audit_df["translation_status"] == "validated_translation"]
    .groupby("gene")["protein_length_excluding_stop"]
    .agg(["count", "min", "max"])
    .to_string()
)

print("\nFailed translations:")
print(
    audit_df[
        audit_df["translation_status"].str.startswith("failed")
    ][
        ["genome_id", "gene", "translation_status"]
    ].to_string(index=False)
)

print("\nSaved protein FASTA:", PROTEIN_FASTA)
print("Saved translation audit:", TRANSLATION_AUDIT)
