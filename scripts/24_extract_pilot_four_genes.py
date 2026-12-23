from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

BASE = Path(__file__).resolve().parents[1]

BLAST_FILE = BASE / "results/tables/blast_pilot_20_four_genes.tsv"
GENOME_DIR = BASE / "data/raw/pilot_genomes"
OUTPUT_DIR = BASE / "data/processed"
TABLE_DIR = BASE / "results/tables"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FASTA = OUTPUT_DIR / "pilot_20_four_gene_candidates.fasta"
AUDIT_FILE = TABLE_DIR / "pilot_20_four_gene_extraction_audit.csv"

EXPECTED_LENGTHS = {
    "gyrA": 2628,
    "gyrB": 2415,
    "parC": 2259,
    "parE": 1893
}

blast = pd.read_csv(BLAST_FILE, sep="\t", dtype={"genome_id": str})

required = [
    "genome_id", "phenotype", "gene", "contig",
    "subject_start", "subject_end", "strand",
    "identity_percent", "alignment_length", "query_length",
    "query_start", "query_end", "query_coverage_percent"
]

missing = set(required) - set(blast.columns)
if missing:
    raise ValueError(f"Missing columns: {sorted(missing)}")

if len(blast) != 80:
    raise ValueError(f"Expected 80 records, found {len(blast)}")

if blast.duplicated(["genome_id", "gene"]).any():
    raise ValueError("Duplicate genome/gene records found.")

sequences = []
audit = []
genome_cache = {}

for _, hit in blast.iterrows():
    genome_id = str(hit["genome_id"])
    gene = hit["gene"]
    contig_id = hit["contig"]
    expected = EXPECTED_LENGTHS[gene]

    row = {
        "genome_id": genome_id,
        "phenotype": hit["phenotype"],
        "gene": gene,
        "contig": contig_id,
        "strand": hit["strand"],
        "subject_start": hit["subject_start"],
        "subject_end": hit["subject_end"],
        "query_start": hit["query_start"],
        "query_end": hit["query_end"],
        "identity_percent": hit["identity_percent"],
        "alignment_length": hit["alignment_length"],
        "query_length": hit["query_length"],
        "query_coverage_percent": hit["query_coverage_percent"],
        "expected_length_bp": expected,
        "observed_length_bp": "",
        "length_difference_bp": "",
        "divisible_by_3": "",
        "status": ""
    }

    try:
        if genome_id not in genome_cache:
            fasta = GENOME_DIR / f"{genome_id}_contigs.fasta"

            if not fasta.exists():
                raise FileNotFoundError(str(fasta))

            genome_cache[genome_id] = SeqIO.to_dict(
                SeqIO.parse(fasta, "fasta")
            )

        records = genome_cache[genome_id]

        if contig_id not in records:
            raise ValueError(f"Contig not found: {contig_id}")

        contig = records[contig_id].seq

        start = int(hit["subject_start"])
        end = int(hit["subject_end"])

        if start < 1 or end < 1:
            raise ValueError("Invalid coordinates.")

        if max(start, end) > len(contig):
            raise ValueError("Coordinates exceed contig length.")

        extracted = contig[min(start, end) - 1:max(start, end)]

        if hit["strand"] == "minus":
            extracted = extracted.reverse_complement()
        elif hit["strand"] != "plus":
            raise ValueError(f"Unknown strand: {hit['strand']}")

        observed = len(extracted)
        difference = expected - observed

        if observed == 0:
            raise ValueError("Empty sequence.")

        if difference < 0:
            raise ValueError("Sequence exceeds expected reference length.")

        status = (
            "full_reference_length_candidate"
            if difference == 0
            else "partial_candidate"
        )

        record = SeqRecord(
            extracted,
            id=f"{genome_id}_{gene}_{hit['phenotype']}",
            description=(
                f"contig={contig_id} identity={hit['identity_percent']} "
                f"coverage={hit['query_coverage_percent']} "
                f"strand={hit['strand']} status={status}"
            )
        )

        sequences.append(record)

        row["observed_length_bp"] = observed
        row["length_difference_bp"] = difference
        row["divisible_by_3"] = observed % 3 == 0
        row["status"] = status

    except Exception as error:
        row["status"] = f"unresolved: {error}"

    audit.append(row)

audit_df = pd.DataFrame(audit)
audit_df.to_csv(AUDIT_FILE, index=False)
SeqIO.write(sequences, OUTPUT_FASTA, "fasta")

print("FOUR-GENE EXTRACTION SUMMARY")
print("============================")
print("BLAST records:", len(blast))
print("Candidate sequences extracted:", len(sequences))
print("Unique genomes:", audit_df["genome_id"].nunique())

print("\nExtraction status:")
print(audit_df["status"].value_counts().to_string())

print("\nStatus by gene:")
print(pd.crosstab(audit_df["gene"], audit_df["status"]).to_string())

print("\nSequence lengths by gene:")
print(
    audit_df.groupby("gene")["observed_length_bp"]
    .agg(["count", "min", "max", "mean"])
    .round(1).to_string()
)

print("\nSequences not divisible by three:")
print(
    audit_df[audit_df["divisible_by_3"] == False][
        ["genome_id", "gene", "observed_length_bp"]
    ].to_string(index=False)
)

print("\nSaved FASTA:", OUTPUT_FASTA)
print("Saved audit:", AUDIT_FILE)

if len(sequences) != 80 or audit_df["status"].str.startswith(
    "unresolved"
).any():
    raise RuntimeError("Extraction validation failed. Inspect the audit.")
