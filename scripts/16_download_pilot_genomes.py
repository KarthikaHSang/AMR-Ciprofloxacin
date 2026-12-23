import csv
import time
import urllib.request
from pathlib import Path

from Bio import SeqIO

INPUT_FILE = Path("results/tables/pilot_20_genomes.csv")
OUTPUT_DIR = Path("data/raw/pilot_genomes")
AUDIT_FILE = Path("results/tables/pilot_genome_download_audit.csv")

BASE_URL = "https://www.bv-brc.org/api/genome_sequence/"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

with INPUT_FILE.open(newline="", encoding="utf-8-sig") as f:
    genomes = list(csv.DictReader(f))

audit = []

for index, genome in enumerate(genomes, start=1):
    genome_id = genome["genome_id"]
    expected_length = int(genome["genome_length"])
    expected_contigs = int(genome["contigs"])

    output_file = OUTPUT_DIR / f"{genome_id}_contigs.fasta"

    url = (
        BASE_URL
        + f"?eq(genome_id,{genome_id})"
        + "&limit(1000)"
        + "&http_accept=application/dna%2Bfasta"
    )

    print(f"\n[{index}/{len(genomes)}] Downloading {genome_id}")

    try:
        request = urllib.request.Request(
            url,
            headers={"User-Agent": "AMR-Ciprofloxacin-Portfolio/1.0"}
        )

        with urllib.request.urlopen(request, timeout=120) as response:
            fasta_text = response.read().decode("utf-8")

        if not fasta_text.strip():
            raise ValueError("Empty FASTA response")

        temporary_file = output_file.with_suffix(".tmp")
        temporary_file.write_text(fasta_text, encoding="utf-8")

        records = list(SeqIO.parse(str(temporary_file), "fasta"))

        if not records:
            temporary_file.unlink(missing_ok=True)
            raise ValueError("No FASTA records found")

        observed_contigs = len(records)
        observed_length = sum(len(record.seq) for record in records)

        contig_match = observed_contigs == expected_contigs
        length_match = observed_length == expected_length

        if contig_match and length_match:
            temporary_file.replace(output_file)
            status = "PASS"
        else:
            temporary_file.unlink(missing_ok=True)
            status = "VALIDATION_FAILED"

        audit.append({
            "genome_id": genome_id,
            "phenotype": genome["phenotype"],
            "sra_accession": genome["sra_accession"],
            "expected_contigs": expected_contigs,
            "observed_contigs": observed_contigs,
            "expected_length": expected_length,
            "observed_length": observed_length,
            "contig_count_match": contig_match,
            "genome_length_match": length_match,
            "status": status,
            "fasta_file": str(output_file) if status == "PASS" else ""
        })

        print("Contigs:", observed_contigs, "/", expected_contigs)
        print("Genome length:", observed_length, "/", expected_length)
        print("Status:", status)

    except Exception as error:
        audit.append({
            "genome_id": genome_id,
            "phenotype": genome["phenotype"],
            "sra_accession": genome["sra_accession"],
            "expected_contigs": expected_contigs,
            "observed_contigs": "",
            "expected_length": expected_length,
            "observed_length": "",
            "contig_count_match": False,
            "genome_length_match": False,
            "status": f"ERROR: {error}",
            "fasta_file": ""
        })

        print("ERROR:", error)

    time.sleep(1)

with AUDIT_FILE.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=audit[0].keys())
    writer.writeheader()
    writer.writerows(audit)

passed = sum(row["status"] == "PASS" for row in audit)

print("\n" + "=" * 60)
print("DOWNLOAD SUMMARY")
print("=" * 60)
print("Total genomes:", len(audit))
print("Passed validation:", passed)
print("Failed or errored:", len(audit) - passed)
print("Audit file:", AUDIT_FILE)
print("FASTA directory:", OUTPUT_DIR)
