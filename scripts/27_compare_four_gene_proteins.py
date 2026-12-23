from pathlib import Path

import pandas as pd
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[1]

ALIGNMENT_DIR = BASE / "data/processed/four_gene_alignments"
OUTPUT_DIR = BASE / "results/tables"

VARIANT_FILE = OUTPUT_DIR / "pilot_20_four_gene_amino_acid_variants.csv"
SUMMARY_FILE = OUTPUT_DIR / "pilot_20_four_gene_isolate_summary.csv"

GENES = ["gyrA", "gyrB", "parC", "parE"]

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

variants = []
isolate_summary = []

for gene in GENES:

    alignment_file = ALIGNMENT_DIR / f"{gene}_protein_alignment.fasta"

    records = list(SeqIO.parse(alignment_file, "fasta"))

    reference_id = f"MG1655_reference_{gene}"

    reference_records = [
        record for record in records
        if record.id == reference_id
    ]

    if len(reference_records) != 1:
        raise ValueError(f"Reference missing or duplicated for {gene}")

    reference = str(reference_records[0].seq)

    if "-" in reference:
        raise ValueError(f"Reference gaps detected in {gene}")

    isolate_records = [
        record for record in records
        if record.id != reference_id
    ]

    print(f"\n{gene}")
    print("-" * len(gene))
    print("Isolates:", len(isolate_records))

    for record in isolate_records:

        sequence = str(record.seq)

        if len(sequence) != len(reference):
            raise ValueError(f"Length mismatch: {record.id}")

        if "-" in sequence:
            raise ValueError(f"Unexpected gap: {record.id}")

        if len(record.id.split("_")) < 3:
            raise ValueError(f"Unexpected sequence ID: {record.id}")

        genome_id, record_gene, phenotype = record.id.split("_", 2)

        if record_gene != gene:
            raise ValueError(f"Gene ID mismatch: {record.id}")

        substitution_count = 0

        for position, (ref_aa, alt_aa) in enumerate(
            zip(reference, sequence), start=1
        ):

            if ref_aa == alt_aa:
                continue

            if ref_aa == "X" or alt_aa == "X":
                raise ValueError(
                    f"Ambiguous amino acid at {record.id}, position {position}"
                )

            substitution_count += 1

            variants.append({
                "genome_id": genome_id,
                "phenotype": phenotype,
                "gene": gene,
                "reference_position": position,
                "reference_amino_acid": ref_aa,
                "alternative_amino_acid": alt_aa,
                "substitution": f"{ref_aa}{position}{alt_aa}"
            })

        isolate_summary.append({
            "genome_id": genome_id,
            "phenotype": phenotype,
            "gene": gene,
            "substitution_count": substitution_count
        })

        print(
            f"{genome_id} | {phenotype} | "
            f"substitutions: {substitution_count}"
        )

variants_df = pd.DataFrame(variants)
summary_df = pd.DataFrame(isolate_summary)

variants_df.to_csv(VARIANT_FILE, index=False)
summary_df.to_csv(SUMMARY_FILE, index=False)

print("\nFOUR-GENE VARIANT SUMMARY")
print("=========================")

print("Total substitution events:", len(variants_df))
print("Unique isolates with substitutions:",
      variants_df["genome_id"].nunique() if len(variants_df) else 0)

print("\nSubstitution events by gene:")
if len(variants_df):
    print(variants_df["gene"].value_counts().sort_index().to_string())
else:
    print("No substitutions detected.")

print("\nSubstitution counts by gene and phenotype:")
print(
    summary_df.groupby(["gene", "phenotype"])["substitution_count"]
    .agg(["count", "sum", "mean"])
    .round(2)
    .to_string()
)

print("\nSaved variants:", VARIANT_FILE)
print("Saved isolate summary:", SUMMARY_FILE)
