from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[1]

DNA_FILE = BASE / "data/processed/pilot_gene_sequences.fasta"
VARIANT_FILE = BASE / "results/tables/pilot_20_genome_amino_acid_variants.csv"
REFERENCE_DIR = BASE / "data/reference"
OUTPUT = BASE / "results/tables/pilot_20_genome_qrdr_codon_validation.csv"

POSITIONS = {
    "gyrA": [83, 87],
    "parC": [80, 84]
}

# Load reference DNA sequences
references = {
    gene: SeqIO.read(
        REFERENCE_DIR / f"{gene}_reference.fasta", "fasta"
    ).seq.upper()
    for gene in POSITIONS
}

# Load existing amino-acid substitution results
variants = pd.read_csv(
    VARIANT_FILE,
    dtype={"genome_id": str}
)

variants["reference_position"] = pd.to_numeric(
    variants["reference_position"]
)

qrdr_variants = variants[
    variants["QRDR_position"].astype(str).str.lower().eq("yes")
]

variant_lookup = {}

for _, row in qrdr_variants.iterrows():
    key = (
        str(row["genome_id"]),
        row["gene"],
        int(row["reference_position"])
    )

    if key in variant_lookup:
        raise ValueError(f"Duplicate QRDR variant entry: {key}")

    variant_lookup[key] = row

# Load all extracted DNA sequences
records = list(SeqIO.parse(DNA_FILE, "fasta"))

if len(records) != 40:
    raise ValueError(f"Expected 40 DNA sequences; found {len(records)}")

sequences = {}

for record in records:
    parts = record.id.split("_")

    if len(parts) < 3:
        raise ValueError(f"Unexpected FASTA header: {record.id}")

    genome_id, gene, phenotype = parts[0], parts[1], parts[2]

    if gene not in POSITIONS:
        raise ValueError(f"Unexpected gene: {gene}")

    key = (genome_id, gene)

    if key in sequences:
        raise ValueError(f"Duplicate DNA sequence: {key}")

    sequences[key] = {
        "sequence": record.seq.upper(),
        "phenotype": phenotype
    }

if len(sequences) != 40:
    raise ValueError("Expected 40 unique genome/gene sequences.")

results = []

for (genome_id, gene), sample in sorted(sequences.items()):
    sample_dna = sample["sequence"]
    reference_dna = references[gene]

    for position in POSITIONS[gene]:
        start = (position - 1) * 3
        end = start + 3

        ref_codon = str(reference_dna[start:end])
        sample_codon = str(sample_dna[start:end])

        if len(ref_codon) != 3 or len(sample_codon) != 3:
            raise ValueError(
                f"Incomplete codon: {genome_id} {gene} {position}"
            )

        ref_aa = str(references[gene][start:end].translate())
        sample_aa = str(sample_dna[start:end].translate())

        key = (genome_id, gene, position)
        reported = variant_lookup.get(key)

        reported_ref = (
            str(reported["reference_amino_acid"])
            if reported is not None else ""
        )
        reported_alt = (
            str(reported["observed_amino_acid"])
            if reported is not None else ""
        )

        reference_check = (
            ref_aa == reported_ref
            if reported is not None else True
        )

        variant_check = (
            sample_aa == reported_alt
            if reported is not None
            else sample_aa == ref_aa
        )

        passed = reference_check and variant_check

        results.append({
            "genome_id": genome_id,
            "phenotype": sample["phenotype"],
            "gene": gene,
            "position": position,
            "reference_codon": ref_codon,
            "sample_codon": sample_codon,
            "reference_amino_acid": ref_aa,
            "observed_amino_acid": sample_aa,
            "variant_reported": reported is not None,
            "reported_amino_acid": reported_alt,
            "reference_check": reference_check,
            "variant_check": variant_check,
            "validation_status": "PASS" if passed else "FAIL"
        })

df = pd.DataFrame(results)
df.to_csv(OUTPUT, index=False)

print("\nQRDR CODON VALIDATION")
print("=" * 55)
print("Total codon checks:", len(df))
print("Passed:", (df["validation_status"] == "PASS").sum())
print("Failed:", (df["validation_status"] == "FAIL").sum())

print("\nResults by gene:")
print(
    df.groupby(["gene", "validation_status"])
      .size()
      .to_string()
)

print("\nResults by phenotype:")
print(
    df.groupby(["phenotype", "validation_status"])
      .size()
      .to_string()
)

print("\nReported QRDR substitutions:")
print(
    df[df["variant_reported"]][
        ["genome_id", "phenotype", "gene", "position",
         "reference_codon", "sample_codon",
         "reference_amino_acid", "observed_amino_acid",
         "validation_status"]
    ].to_string(index=False)
)

print("\nSaved:", OUTPUT.relative_to(BASE))
