from pathlib import Path
import csv

from Bio import SeqIO

BASE = Path(__file__).resolve().parents[1]

DATA = BASE / "data/processed"
OUTPUT = BASE / "results/tables/pilot_20_genome_amino_acid_variants.csv"

QRDR = {
    "gyrA": {83, 87},
    "parC": {80, 84}
}

genes = ["gyrA", "parC"]
variants = []

for gene in genes:
    alignment_file = DATA / f"{gene}_pilot_alignment.fasta"
    records = list(SeqIO.parse(alignment_file, "fasta"))

    reference_id = f"REFERENCE_{gene}"
    reference_records = [
        record for record in records if record.id == reference_id
    ]

    if len(reference_records) != 1:
        raise ValueError(f"Expected one reference for {gene}")

    reference = str(reference_records[0].seq)

    if "-" in reference:
        raise ValueError(f"Reference contains alignment gaps: {gene}")

    for record in records:
        if record.id == reference_id:
            continue

        sample = str(record.seq)

        if len(sample) != len(reference):
            raise ValueError(f"Length mismatch: {record.id}")

        if "-" in sample:
            raise ValueError(f"Unexpected alignment gap: {record.id}")

        parts = record.id.split("_")

        if len(parts) != 3:
            raise ValueError(f"Unexpected sequence ID: {record.id}")

        genome_id, record_gene, phenotype = parts

        if record_gene != gene:
            raise ValueError(f"Gene mismatch: {record.id}")

        for index, (ref_aa, sample_aa) in enumerate(
            zip(reference, sample), start=1
        ):
            if ref_aa == sample_aa:
                continue

            variants.append({
                "genome_id": genome_id,
                "phenotype": phenotype,
                "gene": gene,
                "reference_position": index,
                "reference_amino_acid": ref_aa,
                "observed_amino_acid": sample_aa,
                "event": "Substitution",
                "QRDR_position": (
                    "Yes" if index in QRDR[gene] else "No"
                )
            })

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

columns = [
    "genome_id",
    "phenotype",
    "gene",
    "reference_position",
    "reference_amino_acid",
    "observed_amino_acid",
    "event",
    "QRDR_position"
]

with open(OUTPUT, "w", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=columns)
    writer.writeheader()
    writer.writerows(variants)

print("AMINO-ACID COMPARISON SUMMARY")
print("=============================")
print("Genomes analysed:", 20)
print("Genes analysed:", len(genes))
print("Total substitutions:", len(variants))

for gene in genes:
    gene_variants = [v for v in variants if v["gene"] == gene]
    qrdr_variants = [
        v for v in gene_variants if v["QRDR_position"] == "Yes"
    ]

    print(f"\n{gene}")
    print("Total substitutions:", len(gene_variants))
    print("QRDR substitutions:", len(qrdr_variants))

print("\nSubstitutions by phenotype:")
for phenotype in ["resistant", "susceptible"]:
    count = sum(v["phenotype"] == phenotype for v in variants)
    print(f"{phenotype}: {count}")

print("\nSaved:", OUTPUT)
