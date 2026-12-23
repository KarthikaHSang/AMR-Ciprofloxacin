
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BASE = Path(__file__).resolve().parents[1]
INPUT = BASE / "results/sequences"
OUTPUT = BASE / "results/proteins"
OUTPUT.mkdir(parents=True, exist_ok=True)

for gene in ("gyrA", "parC"):
    for phenotype in ("resistant", "susceptible"):

        dna_file = INPUT / f"{gene}_{phenotype}.fasta"
        record = SeqIO.read(dna_file, "fasta")

        dna = record.seq.upper()

        if len(dna) % 3 != 0:
            raise ValueError(f"{gene}_{phenotype}: DNA length not divisible by 3")

        protein = dna.translate(to_stop=False)

        # Remove the terminal stop codon, if present.
        if str(protein).endswith("*"):
            protein = protein[:-1]

        if "*" in str(protein):
            raise ValueError(
                f"Internal stop codon found in {gene}_{phenotype}"
            )

        output_record = SeqRecord(
            protein,
            id=f"{gene}_{phenotype}",
            description="Translated pilot protein"
        )

        output_file = OUTPUT / f"{gene}_{phenotype}.fasta"
        SeqIO.write(output_record, output_file, "fasta")

        print(
            f"{gene} | {phenotype} | "
            f"{len(dna)} bp | {len(protein)} amino acids"
        )

print("\nTranslation complete.")
