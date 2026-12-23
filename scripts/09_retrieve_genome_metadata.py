import pandas as pd
import subprocess
import json
import time
from pathlib import Path

mapping_file = Path("results/tables/ciprofloxacin_2733_sra_mapping.csv")
output_file = Path("results/tables/genome_metadata_2733_repaired.csv")

df = pd.read_csv(mapping_file, dtype=str)
genome_ids = df["Genome ID"].dropna().unique().tolist()

fields = [
    "genome_id",
    "genome_name",
    "assembly_accession",
    "sra_accession",
    "genome_length",
    "contigs",
    "contig_n50",
    "sequencing_status",
    "collection_year",
    "isolation_country"
]

batch_size = 50
results = []
failed_batches = []

print("Total genomes:", len(genome_ids))
print("Batch size:", batch_size)

for start in range(0, len(genome_ids), batch_size):
    batch = genome_ids[start:start + batch_size]
    id_list = ",".join(batch)

    url = (
        "https://" + "www.bv-brc.org/api/genome/"
        f"?in(genome_id,({id_list}))"
        f"&select({','.join(fields)})"
        f"&limit({len(batch)})"
    )

    try:
        response = subprocess.run(
            ["curl", "-f", "-sS", "-L", "--max-time", "90", url],
            capture_output=True,
            text=True,
            check=True
        )

        data = json.loads(response.stdout)

        if not isinstance(data, list):
            raise ValueError("Unexpected API response: expected a list")

        results.extend(data)

    except Exception as error:
        failed_batches.append(start)
        print(f"Batch starting at {start} failed: {error}")

    metadata = pd.DataFrame(results, columns=fields)
    metadata.to_csv(output_file, index=False)

    completed = min(start + batch_size, len(genome_ids))
    print(f"Processed batch: {completed}/{len(genome_ids)}")

    time.sleep(0.3)

print("\nRetrieval finished")
print("Records retrieved:", len(results))
print("Unique genome IDs:", metadata["genome_id"].nunique())
print("Assembly accessions:", metadata["assembly_accession"].notna().sum())
print("Genome lengths:", metadata["genome_length"].notna().sum())
print("Countries:", metadata["isolation_country"].notna().sum())
print("Failed batches:", len(failed_batches))
print("Saved to:", output_file)

if failed_batches:
    print("Failed batch starting positions:", failed_batches)
