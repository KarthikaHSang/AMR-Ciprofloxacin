
from pathlib import Path
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[1]
DNA_DIR = BASE / "results/sequences"
REF_DIR = BASE / "data/reference"

genes = {
    "gyrA": [83, 87],
    "parC": [80, 84]
}

for gene, positions in genes.items():

    reference = SeqIO.read(
        REF_DIR / f"{gene}_reference.fasta", "fasta"
    ).seq.upper()

    print(f"\n{gene}")

    for phenotype in ("resistant", "susceptible"):

        sample = SeqIO.read(
            DNA_DIR / f"{gene}_{phenotype}.fasta", "fasta"
        ).seq.upper()

        print(f"\n  {phenotype}")

        for position in positions:
            start = (position - 1) * 3
            end = start + 3

            ref_codon = reference[start:end]
            sample_codon = sample[start:end]

            ref_aa = ref_codon.translate()
            sample_aa = sample_codon.translate()

            print(
                f"  Position {position}: "
                f"{ref_codon} ({ref_aa}) -> "
                f"{sample_codon} ({sample_aa})"
            )

print("\nCodon validation complete.")
