from pathlib import Path
import subprocess
import pandas as pd
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
ENV = ROOT / "mlst_environment"

COHORT = ROOT / "results/tables/pilot_20_genome_isolate_summary.csv"
ASSEMBLY_DIR = ROOT / "data/raw/pilot_genomes"
OUTPUT = ROOT / "results/tables/pilot_20_achtman_mlst_results.csv"
LOG = ROOT / "results/logs/pilot_20_achtman_mlst.log"

SCHEME = "ecoli_achtman_4"
LOCI = ["adk", "fumC", "gyrB", "icd", "mdh", "purA", "recA"]

cohort = pd.read_csv(COHORT, dtype={"genome_id": str})

if len(cohort) != 20 or cohort["genome_id"].nunique() != 20:
    sys.exit("ERROR: Expected exactly 20 unique cohort isolates.")

results = []
logs = []

for _, isolate in cohort.iterrows():
    genome_id = isolate["genome_id"]
    assembly = ASSEMBLY_DIR / f"{genome_id}_contigs.fasta"

    if not assembly.exists():
        sys.exit(f"ERROR: Assembly missing for {genome_id}: {assembly}")

    print(f"Typing {genome_id} ({isolate['phenotype']})...")

    run = subprocess.run(
        [
            "pixi", "run", "mlst",
            "--scheme", SCHEME,
            str(assembly)
        ],
        cwd=ENV,
        capture_output=True,
        text=True
    )

    logs.append(
        f"\n===== {genome_id} =====\n"
        f"STDOUT:\n{run.stdout}\nSTDERR:\n{run.stderr}\n"
    )

    if run.returncode != 0:
        sys.exit(f"ERROR: MLST failed for {genome_id}.")

    lines = [
        line for line in run.stdout.splitlines()
        if SCHEME in line and "\t" in line
    ]

    if len(lines) != 1:
        sys.exit(
            f"ERROR: Expected one MLST result for {genome_id}; "
            f"found {len(lines)}."
        )

    fields = lines[0].split("\t")

    if len(fields) != 10 or fields[1] != SCHEME:
        sys.exit(f"ERROR: Unexpected MLST output for {genome_id}: {lines[0]}")

    record = {
        "genome_id": genome_id,
        "phenotype": isolate["phenotype"],
        "sequence_type": fields[2],
        "scheme": fields[1],
    }

    for expected_locus, field in zip(LOCI, fields[3:]):
        match = re.fullmatch(r"([A-Za-z0-9_]+)\(([^)]*)\)", field)

        if not match or match.group(1) != expected_locus:
            sys.exit(
                f"ERROR: Unexpected allele field for {genome_id}: {field}"
            )

        record[expected_locus] = match.group(2)

    record["called_loci"] = sum(
        record[locus] not in {"-", "?", ""}
        for locus in LOCI
    )

    results.append(record)

LOG.parent.mkdir(parents=True, exist_ok=True)
OUTPUT.parent.mkdir(parents=True, exist_ok=True)

pd.DataFrame(results).to_csv(OUTPUT, index=False)

LOG.write_text("\n".join(logs))

print("\n===== MLST COHORT SUMMARY =====")
result_df = pd.DataFrame(results)

print("Isolates typed:", len(result_df))
print("\nSequence types:")
print(result_df["sequence_type"].value_counts(dropna=False).to_string())

print("\nLocus call completeness:")
print(result_df["called_loci"].value_counts().sort_index().to_string())

print("\nSaved:", OUTPUT.relative_to(ROOT))
print("Diagnostic log:", LOG.relative_to(ROOT))
