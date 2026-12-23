from pathlib import Path
import subprocess
import shutil

from Bio import SeqIO

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data/processed"
REFERENCE = BASE / "data/reference"

if shutil.which("mafft") is None:
    raise RuntimeError("MAFFT is not installed or not available in PATH.")

genes = ["gyrA", "parC"]

for gene in genes:
    reference_file = REFERENCE / f"{gene}_protein.fasta"
    sample_file = DATA / f"{gene}_pilot_proteins.fasta"

    combined_file = DATA / f"{gene}_combined_proteins.fasta"
    alignment_file = DATA / f"{gene}_pilot_alignment.fasta"

    reference_records = list(SeqIO.parse(reference_file, "fasta"))
    sample_records = list(SeqIO.parse(sample_file, "fasta"))

    if len(reference_records) != 1:
        raise ValueError(f"Expected one reference sequence for {gene}.")

    reference_records[0].id = f"REFERENCE_{gene}"
    reference_records[0].description = "Reference protein"

    if len(sample_records) != 20:
        raise ValueError(f"Expected 20 sample proteins for {gene}.")

    SeqIO.write(
        reference_records + sample_records,
        combined_file,
        "fasta"
    )

    command = [
        "mafft",
        "--auto",
        "--inputorder",
        str(combined_file)
    ]

    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        check=True
    )

    alignment_file.write_text(result.stdout)

    aligned = list(SeqIO.parse(alignment_file, "fasta"))

    lengths = {len(record.seq) for record in aligned}

    if len(aligned) != 21 or len(lengths) != 1:
        raise RuntimeError(f"Alignment validation failed for {gene}.")

    print(f"\n{gene}")
    print("Sequences aligned:", len(aligned))
    print("Alignment length:", lengths.pop(), "columns")
    print("Validation: PASSED")

print("\nBoth protein alignments completed.")
