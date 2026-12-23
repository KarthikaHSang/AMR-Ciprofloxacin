from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

BASE = Path(__file__).resolve().parents[1]

BLAST_FILE = BASE / "results/tables/blast_pilot_20_genomes.tsv"
COHORT_FILE = BASE / "results/tables/pilot_20_genomes.csv"
GENOME_DIR = BASE / "data/raw/pilot_genomes"

OUTPUT_DIR = BASE / "data/processed"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FASTA = OUTPUT_DIR / "pilot_gene_sequences.fasta"
AUDIT_FILE = BASE / "results/tables/pilot_gene_extraction_audit.csv"

EXPECTED_LENGTHS = {
    "gyrA": 2628,
    "parC": 2259
}

blast = pd.read_csv(BLAST_FILE, sep="\t", dtype={"genome_id": str})
cohort = pd.read_csv(COHORT_FILE, dtype={"genome_id": str})

sequences = []
audit = []

for _, hit in blast.iterrows():
    genome_id = str(hit["genome_id"])
    gene = hit["gene"]
    fasta = GENOME_DIR / f"{genome_id}_contigs.fasta"

    try:
        records = SeqIO.to_dict(SeqIO.parse(fasta, "fasta"))
        contig_id = hit["contig"]

        if contig_id not in records:
            raise ValueError(f"Contig not found: {contig_id}")

        contig = records[contig_id].seq

        start = int(hit["subject_start"])
        end = int(hit["subject_end"])

        extracted = contig[min(start, end) - 1:max(start, end)]

        if hit["strand"] == "minus":
            extracted = extracted.reverse_complement()

        observed_length = len(extracted)
        expected_length = EXPECTED_LENGTHS[gene]

        if observed_length != expected_length:
            raise ValueError(
                f"Expected {expected_length} bp, got {observed_length}"
            )

        phenotype = hit["phenotype"]
        record_id = f"{genome_id}_{gene}_{phenotype}"

        record = SeqRecord(
            extracted,
            id=record_id,
            description=(
                f"contig={contig_id} "
                f"identity={hit['identity_percent']} "
                f"strand={hit['strand']}"
            )
        )

        sequences.append(record)

        audit.append({
            "genome_id": genome_id,
            "phenotype": phenotype,
            "gene": gene,
            "contig": contig_id,
            "strand": hit["strand"],
            "sequence_length": observed_length,
            "expected_length": expected_length,
            "status": "passed"
        })

    except Exception as error:
        audit.append({
            "genome_id": genome_id,
            "phenotype": hit["phenotype"],
            "gene": gene,
            "contig": hit["contig"],
            "strand": hit["strand"],
            "sequence_length": "",
            "expected_length": EXPECTED_LENGTHS.get(gene, ""),
            "status": f"failed: {error}"
        })

audit_df = pd.DataFrame(audit)
audit_df.to_csv(AUDIT_FILE, index=False)

if len(sequences) != 40 or not (audit_df["status"] == "passed").all():
    raise RuntimeError(
        "Extraction validation failed. Inspect the audit CSV."
    )

SeqIO.write(sequences, OUTPUT_FASTA, "fasta")

print("GENE EXTRACTION SUMMARY")
print("=======================")
print("Sequences extracted:", len(sequences))
print("\nSequences per gene:")
print(audit_df["gene"].value_counts().to_string())
print("\nExtraction status:")
print(audit_df["status"].value_counts().to_string())
print("\nSaved FASTA:", OUTPUT_FASTA)
print("Saved audit:", AUDIT_FILE)
