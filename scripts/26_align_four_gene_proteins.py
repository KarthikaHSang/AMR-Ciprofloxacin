from pathlib import Path
import shutil
import subprocess

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

BASE = Path(__file__).resolve().parents[1]

PROTEIN_FASTA = (
    BASE / "data/processed/pilot_20_four_gene_validated_proteins.fasta"
)

REFERENCE_DIR = BASE / "data/reference"
OUTPUT_DIR = BASE / "data/processed/four_gene_alignments"
AUDIT_FILE = BASE / "results/tables/pilot_20_four_gene_alignment_audit.csv"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
AUDIT_FILE.parent.mkdir(parents=True, exist_ok=True)

EXPECTED_LENGTHS = {
    "gyrA": 875,
    "gyrB": 804,
    "parC": 752,
    "parE": 630
}

mafft = shutil.which("mafft")

if mafft is None:
    raise RuntimeError("MAFFT was not found. Check its installation.")

all_proteins = list(SeqIO.parse(PROTEIN_FASTA, "fasta"))

if len(all_proteins) != 68:
    raise ValueError(
        f"Expected 68 validated proteins, found {len(all_proteins)}"
    )

audit = []

for gene, expected_length in EXPECTED_LENGTHS.items():

    reference_file = REFERENCE_DIR / f"{gene}_protein.fasta"

    if not reference_file.exists():
        raise FileNotFoundError(reference_file)

    reference_records = list(SeqIO.parse(reference_file, "fasta"))

    if len(reference_records) != 1:
        raise ValueError(
            f"Expected one reference protein for {gene}"
        )

    reference = reference_records[0]

    if len(reference.seq) != expected_length:
        raise ValueError(
            f"{gene} reference length is {len(reference.seq)}, "
            f"expected {expected_length}"
        )

    isolate_records = [
        record for record in all_proteins
        if record.id.split("_")[1] == gene
    ]

    if not isolate_records:
        raise ValueError(f"No isolate proteins found for {gene}")

    for record in isolate_records:
        if len(record.seq) != expected_length:
            raise ValueError(
                f"Unexpected protein length: {record.id}"
            )

    reference_record = SeqRecord(
        reference.seq,
        id=f"MG1655_reference_{gene}",
        description=f"NC_000913.3 {gene}"
    )

    combined = [reference_record] + isolate_records

    input_file = OUTPUT_DIR / f"{gene}_alignment_input.fasta"
    output_file = OUTPUT_DIR / f"{gene}_protein_alignment.fasta"

    SeqIO.write(combined, input_file, "fasta")

    result = subprocess.run(
        [mafft, "--auto", "--quiet", str(input_file)],
        capture_output=True,
        text=True
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"MAFFT failed for {gene}: {result.stderr}"
        )

    output_file.write_text(result.stdout)

    aligned = list(SeqIO.parse(output_file, "fasta"))

    if len(aligned) != len(combined):
        raise ValueError(
            f"Sequence count changed during {gene} alignment"
        )

    alignment_lengths = {len(record.seq) for record in aligned}

    if len(alignment_lengths) != 1:
        raise ValueError(
            f"Inconsistent alignment lengths for {gene}"
        )

    aligned_reference = next(
        record for record in aligned
        if record.id == f"MG1655_reference_{gene}"
    )

    reference_gaps = str(aligned_reference.seq).count("-")

    isolate_gaps = sum(
        str(record.seq).count("-")
        for record in aligned
        if record.id != f"MG1655_reference_{gene}"
    )

    audit.append({
        "gene": gene,
        "isolate_proteins": len(isolate_records),
        "total_sequences_including_reference": len(aligned),
        "reference_length_aa": expected_length,
        "alignment_length_aa": alignment_lengths.pop(),
        "reference_gap_count": reference_gaps,
        "total_isolate_gap_count": isolate_gaps,
        "alignment_status": "passed"
    })

    print(f"\n{gene}")
    print("-" * len(gene))
    print("Isolate proteins:", len(isolate_records))
    print("Total sequences:", len(aligned))
    print("Alignment length:", len(aligned[0].seq))
    print("Reference gaps:", reference_gaps)
    print("Total isolate gaps:", isolate_gaps)
    print("Saved:", output_file)

audit_df = pd.DataFrame(audit)
audit_df.to_csv(AUDIT_FILE, index=False)

print("\nFOUR-GENE ALIGNMENT SUMMARY")
print("===========================")
print(audit_df.to_string(index=False))
print("\nSaved audit:", AUDIT_FILE)
