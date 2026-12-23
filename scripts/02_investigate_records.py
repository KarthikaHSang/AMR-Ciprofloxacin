import pandas as pd

FILE = "data/raw/ecoli_ciprofloxacin_lab_batch01.csv"

df = pd.read_csv(FILE, dtype=str)

# Clean column names and phenotype labels
df.columns = df.columns.str.strip()

df["Resistant Phenotype"] = (
    df["Resistant Phenotype"].str.strip().str.capitalize()
)

print("\n--- DATASET OVERVIEW ---")
print("Rows:", len(df))
print("Unique genomes:", df["Genome ID"].nunique())

print("\n--- PHENOTYPE COUNTS ---")
print(df["Resistant Phenotype"].value_counts(dropna=False))

print("\n--- GENOMES WITH MULTIPLE RECORDS ---")
records_per_genome = df.groupby("Genome ID").size()
print("Genomes with multiple records:", (records_per_genome > 1).sum())

print("\n--- CONFLICTING PHENOTYPES ---")
phenotype_counts = (
    df.dropna(subset=["Resistant Phenotype"])
      .groupby("Genome ID")["Resistant Phenotype"]
      .nunique()
)

conflicting_genomes = phenotype_counts[phenotype_counts > 1]
print("Genomes with conflicting labels:", len(conflicting_genomes))
print(conflicting_genomes.head(10))


