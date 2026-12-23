
import pandas as pd

FILE = "data/raw/ecoli_ciprofloxacin_lab_batch01.csv"

df = pd.read_csv(FILE, dtype=str)
df.columns = df.columns.str.strip()

# Keep records with S/R labels
df["Resistant Phenotype"] = (
    df["Resistant Phenotype"].str.strip().str.capitalize()
)

df["Measurement Value"] = pd.to_numeric(
    df["Measurement Value"], errors="coerce"
)

# Focus on MIC and broth dilution records
mic = df[
    df["Laboratory Typing Method"].isin(
        ["MIC", "Broth dilution"]
    )
    & (df["Measurement Unit"] == "mg/L")
    & (df["Resistant Phenotype"].isin(
        ["Susceptible", "Resistant"]
    ))
].copy()

# Investigate values between 0.5 and 2 mg/L
grey_zone = mic[
    mic["Measurement Value"].between(0.5, 2)
].copy()

print("\n--- GREY-ZONE RECORDS ---")
print("Total records:", len(grey_zone))

print("\n--- PHENOTYPE COUNTS ---")
print(grey_zone["Resistant Phenotype"].value_counts())

print("\n--- MIC VALUE VS PHENOTYPE ---")
print(pd.crosstab(
    grey_zone["Measurement"],
    grey_zone["Resistant Phenotype"]
))

print("\n--- PHENOTYPE BY STUDY ---")
print(pd.crosstab(
    grey_zone["PubMed"],
    grey_zone["Resistant Phenotype"]
))

print("\n--- UNIQUE GENOMES ---")
print(grey_zone["Genome ID"].nunique())
