from pathlib import Path
import csv
import shutil
import subprocess

BASE = Path(__file__).resolve().parents[1]

COHORT = BASE / "results/tables/pilot_20_genomes.csv"
QUERY = BASE / "data/reference/four_gene_queries.fasta"
GENOME_DIR = BASE / "data/raw/pilot_genomes"

HIT_OUTPUT = BASE / "results/tables/blast_pilot_20_four_genes.tsv"
AUDIT_OUTPUT = BASE / "results/tables/blast_pilot_20_four_gene_audit.csv"

OUTFMT = (
    "6 qseqid sseqid pident length qlen "
    "qstart qend sstart send sstrand "
    "evalue bitscore qcovhsp"
)

GENES = ["gyrA", "gyrB", "parC", "parE"]

if shutil.which("blastn") is None:
    raise RuntimeError("blastn was not found.")

if not COHORT.exists() or not QUERY.exists():
    raise FileNotFoundError("The cohort CSV or four-gene query FASTA is missing.")

with open(COHORT, newline="") as file:
    genomes = list(csv.DictReader(file))

query_genes = {}
from Bio import SeqIO

for record in SeqIO.parse(QUERY, "fasta"):
    gene = record.id.split("_")[0]
    if gene not in GENES or gene in query_genes:
        raise ValueError(f"Unexpected or duplicate query: {record.id}")
    query_genes[gene] = len(record.seq)

if set(query_genes) != set(GENES):
    raise ValueError(f"Incorrect query genes found: {query_genes}")

hit_columns = [
    "genome_id", "phenotype", "collection_year", "sra_accession",
    "gene", "query_id", "contig", "identity_percent",
    "alignment_length", "query_length", "query_start", "query_end",
    "subject_start", "subject_end", "strand",
    "evalue", "bit_score", "query_coverage_percent"
]

audit_columns = [
    "genome_id", "phenotype", "gene", "query_length",
    "status", "hit_count", "best_identity_percent",
    "best_query_coverage_percent", "best_contig", "error"
]

all_hits = []
audit = []

for genome in genomes:
    genome_id = genome["genome_id"]
    fasta = GENOME_DIR / f"{genome_id}_contigs.fasta"

    print(f"Searching {genome_id} ({genome['phenotype']})...")

    if not fasta.exists():
        for gene in GENES:
            audit.append({
                "genome_id": genome_id,
                "phenotype": genome["phenotype"],
                "gene": gene,
                "query_length": query_genes[gene],
                "status": "missing_assembly",
                "hit_count": 0,
                "best_identity_percent": "",
                "best_query_coverage_percent": "",
                "best_contig": "",
                "error": "Assembly FASTA not found"
            })
        continue

    command = [
        "blastn",
        "-task", "megablast",
        "-query", str(QUERY),
        "-subject", str(fasta),
        "-outfmt", OUTFMT,
        "-max_target_seqs", "100",
        "-max_hsps", "20"
    ]

    try:
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=True
        )

        hits_by_gene = {gene: [] for gene in GENES}

        for line in result.stdout.splitlines():
            if not line.strip():
                continue

            fields = line.split("\t")
            query_id = fields[0]
            gene = query_id.split("_")[0]

            if gene not in GENES:
                continue

            hit = [
                genome_id,
                genome["phenotype"],
                genome["collection_year"],
                genome["sra_accession"],
                gene,
                query_id,
                *fields[1:]
            ]

            all_hits.append(hit)
            hits_by_gene[gene].append(hit)

        for gene in GENES:
            gene_hits = hits_by_gene[gene]
            gene_hits.sort(
                key=lambda hit: (
                    float(hit[16]),
                    float(hit[17]),
                    float(hit[7])
                ),
                reverse=True
            )

            if not gene_hits:
                status = "no_hits"
                best = None
            else:
                status = "single_reported_hit" if len(gene_hits) == 1 else "multiple_reported_hits"
                best = gene_hits[0]

            audit.append({
                "genome_id": genome_id,
                "phenotype": genome["phenotype"],
                "gene": gene,
                "query_length": query_genes[gene],
                "status": status,
                "hit_count": len(gene_hits),
                "best_identity_percent": best[7] if best else "",
                "best_query_coverage_percent": best[17] if best else "",
                "best_contig": best[6] if best else "",
                "error": ""
            })

    except subprocess.CalledProcessError as error:
        for gene in GENES:
            audit.append({
                "genome_id": genome_id,
                "phenotype": genome["phenotype"],
                "gene": gene,
                "query_length": query_genes[gene],
                "status": "blast_error",
                "hit_count": 0,
                "best_identity_percent": "",
                "best_query_coverage_percent": "",
                "best_contig": "",
                "error": error.stderr.strip()
            })

with open(HIT_OUTPUT, "w", newline="") as file:
    writer = csv.writer(file, delimiter="\t")
    writer.writerow(hit_columns)
    writer.writerows(all_hits)

with open(AUDIT_OUTPUT, "w", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=audit_columns)
    writer.writeheader()
    writer.writerows(audit)

print("\nFOUR-GENE BLAST SUMMARY")
print("=======================")
print("Genomes:", len(genomes))
print("Expected genome-gene combinations:", len(genomes) * len(GENES))
print("Audit rows:", len(audit))
print("Total reported hits:", len(all_hits))

for status in [
    "single_reported_hit",
    "multiple_reported_hits",
    "no_hits",
    "missing_assembly",
    "blast_error"
]:
    print(f"{status}: {sum(row['status'] == status for row in audit)}")

print("\nSaved:", HIT_OUTPUT.name)
print("Saved:", AUDIT_OUTPUT.name)