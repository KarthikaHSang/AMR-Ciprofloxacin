
from pathlib import Path
from Bio import SeqIO, AlignIO
from Bio.SeqRecord import SeqRecord
from io import StringIO
import subprocess
import csv

BASE = Path(__file__).resolve().parents[1]

PROTEIN_DIR = BASE / "results/proteins"
REFERENCE_DIR = BASE / "data/reference"
ALIGNMENT_DIR = BASE / "results/alignments"

ALIGNMENT_DIR.mkdir(parents=True, exist_ok=True)

genes = {
    "gyrA": [83, 87],
    "parC": [80, 84]
}

results = []

for gene, qrdr_positions in genes.items():

    reference = SeqIO.read(
        REFERENCE_DIR / f"{gene}_protein.fasta", "fasta"
    )

    for phenotype in ("resistant", "susceptible"):

        sample = SeqIO.read(
            PROTEIN_DIR / f"{gene}_{phenotype}.fasta", "fasta"
        )

        input_file = ALIGNMENT_DIR / f"{gene}_{phenotype}_input.fasta"
        output_file = ALIGNMENT_DIR / f"{gene}_{phenotype}_aligned.fasta"

        SeqIO.write([reference, sample], input_file, "fasta")

        command = [
            "mafft",
            "--auto",
            "--quiet",
            str(input_file)
        ]

        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=True
        )

        output_file.write_text(completed.stdout)

        alignment = AlignIO.read(
            StringIO(completed.stdout), "fasta"
        )

        ref_seq = str(alignment[0].seq)
        sample_seq = str(alignment[1].seq)

        ref_position = 0
        sample_position = 0

        for ref_aa, sample_aa in zip(ref_seq, sample_seq):

            if ref_aa != "-":
                ref_position += 1

            if sample_aa != "-":
                sample_position += 1

            if ref_aa == sample_aa:
                continue

            if ref_aa == "-":
                event = "Insertion"
            elif sample_aa == "-":
                event = "Deletion"
            else:
                event = "Substitution"

            results.append({
                "Gene": gene,
                "Genome phenotype": phenotype,
                "Reference position": ref_position,
                "Reference amino acid": ref_aa,
                "Observed amino acid": sample_aa,
                "Sample position": sample_position,
                "Event": event,
                "QRDR position": (
                    "Yes" if ref_position in qrdr_positions else "No"
                )
            })

        print(
            f"{gene} | {phenotype}: "
            f"alignment length {len(ref_seq)} columns"
        )

output_csv = BASE / "results/tables/pilot_amino_acid_variants.csv"
output_csv.parent.mkdir(parents=True, exist_ok=True)

fields = [
    "Gene",
    "Genome phenotype",
    "Reference position",
    "Reference amino acid",
    "Observed amino acid",
    "Sample position",
    "Event",
    "QRDR position"
]

with open(output_csv, "w", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=fields)
    writer.writeheader()
    writer.writerows(results)

print("\nProtein comparison complete.")
print(f"Total differences: {len(results)}")
print(f"Saved: {output_csv}")

print("\nQRDR differences:")

for row in results:
    if row["QRDR position"] == "Yes":
        print(
            f'{row["Gene"]} | {row["Genome phenotype"]} | '
            f'{row["Reference amino acid"]}'
            f'{row["Reference position"]}'
            f'{row["Observed amino acid"]} | '
            f'{row["Event"]}'
        )
