
import pandas as pd

FILE = "data/raw/ecoli_ciprofloxacin_lab_batch01.csv"

df = pd.read_csv(FILE, dtype=str)
df.columns = df.columns.str.strip()

df["Resistant Phenotype"] = (
    df["Resistant Phenotype"].str.strip().str.capitalize()
)

# Identify conflicting genomes
counts = (
    df.dropna(subset=["Resistant Phenotype"])
      .groupby("Genome ID")["Resistant Phenotype"]
      .nunique()
)

conflicting_genomes = counts[counts > 1].index

conflicts = df[
    df["Genome ID"].isin(conflicting_genomes)
].copy()

# Focus on the six genomes from study 29184361
study_29184361 = conflicts[
    conflicts["PubMed"] == "29184361"
]

print("\n--- STUDY 29184361: CONFLICTING RECORDS ---")

columns = [
    "Genome ID",
    "Resistant Phenotype",
    "Measurement",
    "Measurement Sign",
    "Measurement Value",
    "Measurement Unit",
    "Laboratory Typing Method",
    "Testing Standard",
    "Testing Standard Year",
    "PubMed",
    "Source"
]

print(
    study_29184361[columns]
    .sort_values("Genome ID")
    .to_string(index=False)
)

# Inspect the individual cross-study disagreement
print("\n--- GENOME 562.42635 ---")

print(
    conflicts[conflicts["Genome ID"] == "562.42635"]
    .to_string(index=False)
)

print("\n--- SUMMARY ---")

print("Conflicting genomes:", len(conflicting_genomes))
print("Records from study 29184361:", len(study_29184361))
