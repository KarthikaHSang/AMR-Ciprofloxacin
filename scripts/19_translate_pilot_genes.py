from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BASE = Path(__file__).resolve().parents[1]

INPUT = BASE / "data/processed/pilot_gene_sequences.fasta"
OUTPUT_DIR = BASE / "data/processed"

EXPECTED_LENGTHS = {
    "gyrA": 875,
    "parC": 752
}

records = list(SeqIO.parse(INPUT, "fasta"))

protein_records = []
counts = {"gyrA": 0, "parC": 0}

for record in records:
    gene = next(
        (name for name in EXPECTED_LENGTHS if f"_{name}_" in record.id),
        None
    )

    if gene is None:
        raise ValueError(f"Cannot identify gene for {record.id}")

    dna = str(record.seq).upper()

    if len(dna) % 3 != 0:
        raise ValueError(f"Sequence length not divisible by 3: {record.id}")

    protein = str(Seq(dna).translate())

    if not protein.endswith("*"):
        raise ValueError(f"Missing terminal stop codon: {record.id}")

    protein = protein[:-1]

    if "*" in protein:
        raise ValueError(f"Internal stop codon: {record.id}")

    expected = EXPECTED_LENGTHS[gene]

    if len(protein) != expected:
        raise ValueError(
            f"{record.id}: expected {expected} aa, got {len(protein)}"
        )

    protein_records.append(
        SeqRecord(
            Seq(protein),
            id=record.id,
            description=f"gene={gene}"
        )
    )

    counts[gene] += 1

if len(protein_records) != 40 or counts != {"gyrA": 20, "parC": 20}:
    raise RuntimeError(f"Unexpected protein counts: {counts}")

for gene in EXPECTED_LENGTHS:
    gene_records = [
        record for record in protein_records
        if f"_{gene}_" in record.id
    ]

    SeqIO.write(
        gene_records,
        OUTPUT_DIR / f"{gene}_pilot_proteins.fasta",
        "fasta"
    )

print("PROTEIN TRANSLATION SUMMARY")
print("============================")
print("Total proteins:", len(protein_records))

for gene, count in counts.items():
    print(f"{gene}: {count}")

print("\nExpected protein lengths:")
for gene, length in EXPECTED_LENGTHS.items():
    print(f"{gene}: {length} amino acids")

print("\nTranslation validation: PASSED")
