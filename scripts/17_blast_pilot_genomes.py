from pathlib import Path
import csv
import shutil
import subprocess

BASE = Path(__file__).resolve().parents[1]

COHORT = BASE / "results/tables/pilot_20_genomes.csv"
QUERY = BASE / "data/reference/qrdr_gene_queries.fasta"
GENOME_DIR = BASE / "data/raw/pilot_genomes"

HIT_OUTPUT = BASE / "results/tables/blast_pilot_20_genomes.tsv"
AUDIT_OUTPUT = BASE / "results/tables/blast_pilot_20_audit.csv"

OUTFMT = (
    "6 qseqid sseqid pident length qlen "
    "qstart qend sstart send sstrand "
    "evalue bitscore qcovhsp"
)

if shutil.which("blastn") is None:
    raise RuntimeError("blastn was not found. Check your BLAST+ installation.")

if not COHORT.exists() or not QUERY.exists():
    raise FileNotFoundError("The cohort CSV or reference query FASTA is missing.")

with open(COHORT, newline="") as file:
    genomes = list(csv.DictReader(file))

hit_columns = [
    "genome_id", "phenotype", "collection_year", "sra_accession",
    "gene", "contig", "identity_percent", "alignment_length",
    "query_length", "query_start", "query_end",
    "subject_start", "subject_end", "strand",
    "evalue", "bit_score", "query_coverage_percent"
]

all_hits = []
audit = []

for genome in genomes:
    genome_id = genome["genome_id"]
    fasta = GENOME_DIR / f"{genome_id}_contigs.fasta"

    print(f"Searching {genome_id} ({genome['phenotype']})...")

    if not fasta.exists():
        audit.append({
            "genome_id": genome_id,
            "phenotype": genome["phenotype"],
            "status": "missing_assembly",
            "hit_count": 0,
            "error": "Assembly FASTA not found"
        })
        continue

    command = [
        "blastn",
        "-task", "megablast",
        "-query", str(QUERY),
        "-subject", str(fasta),
        "-outfmt", OUTFMT,
        "-max_target_seqs", "20",
        "-max_hsps", "5"
    ]

    try:
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=True
        )

        lines = [
            line for line in result.stdout.splitlines()
            if line.strip()
        ]

        for line in lines:
            fields = line.split("\t")

            all_hits.append([
                genome_id,
                genome["phenotype"],
                genome["collection_year"],
                genome["sra_accession"],
                *fields
            ])

        audit.append({
            "genome_id": genome_id,
            "phenotype": genome["phenotype"],
            "status": "searched" if lines else "no_hits",
            "hit_count": len(lines),
            "error": ""
        })

    except subprocess.CalledProcessError as error:
        audit.append({
            "genome_id": genome_id,
            "phenotype": genome["phenotype"],
            "status": "blast_error",
            "hit_count": 0,
            "error": error.stderr.strip()
        })

with open(HIT_OUTPUT, "w", newline="") as file:
    writer = csv.writer(file, delimiter="\t")
    writer.writerow(hit_columns)
    writer.writerows(all_hits)

with open(AUDIT_OUTPUT, "w", newline="") as file:
    writer = csv.DictWriter(
        file,
        fieldnames=[
            "genome_id", "phenotype", "status", "hit_count", "error"
        ]
    )
    writer.writeheader()
    writer.writerows(audit)

print("\nBLAST SEARCH SUMMARY")
print("====================")
print("Genomes in cohort:", len(genomes))
print("Genomes searched:", sum(
    row["status"] in ("searched", "no_hits") for row in audit
))
print("Genomes with BLAST errors:", sum(
    row["status"] == "blast_error" for row in audit
))
print("Missing assemblies:", sum(
    row["status"] == "missing_assembly" for row in audit
))
print("Total reported hits:", len(all_hits))
print("\nSaved:", HIT_OUTPUT.name)
print("Saved:", AUDIT_OUTPUT.name)
