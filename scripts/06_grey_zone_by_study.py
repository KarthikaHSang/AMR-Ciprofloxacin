

import pandas as pd

FILE = "data/raw/ecoli_ciprofloxacin_lab_batch01.csv"

df = pd.read_csv(FILE, dtype=str)
df.columns = df.columns.str.strip()

# Clean text fields
columns = [
    "Resistant Phenotype",
    "Laboratory Typing Method",
    "Measurement Unit",
    "Measurement",
    "Measurement Sign",
    "Testing Standard",
    "Testing Standard Year",
    "PubMed"
]

for col in columns:
    df[col] = df[col].str.strip()

# Standardise phenotype and standard names
df["Resistant Phenotype"] = (
    df["Resistant Phenotype"].str.capitalize()
)

df["Testing Standard"] = (
    df["Testing Standard"].str.upper()
)

# Convert measurement value to numeric
df["Measurement Value"] = pd.to_numeric(
    df["Measurement Value"], errors="coerce"
)

# Select labelled MIC / broth dilution records
mic = df[
    df["Laboratory Typing Method"].isin(
        ["MIC", "Broth dilution"]
    )
    & (df["Measurement Unit"] == "mg/L")
    & (df["Resistant Phenotype"].isin(
        ["Susceptible", "Resistant"]
    ))
].copy()

# Retain exploratory numerical interval
grey_zone = mic[
    mic["Measurement Value"].between(0.5, 2)
].copy()

print("\n--- DATASET OVERVIEW ---")
print("Total records:", len(grey_zone))
print("Unique genomes:", grey_zone["Genome ID"].nunique())
print("Unique studies:", grey_zone["PubMed"].nunique())

# Fill missing grouping fields for display
group_columns = [
    "PubMed",
    "Testing Standard",
    "Testing Standard Year",
    "Laboratory Typing Method",
    "Measurement",
    "Measurement Sign"
]

for col in group_columns:
    grey_zone[col] = grey_zone[col].fillna("Missing")

print("\n--- PHENOTYPE BY STUDY, YEAR, METHOD AND MIC ---")

summary = pd.crosstab(
    [
        grey_zone["PubMed"],
        grey_zone["Testing Standard"],
        grey_zone["Testing Standard Year"],
        grey_zone["Laboratory Typing Method"],
        grey_zone["Measurement"],
        grey_zone["Measurement Sign"]
    ],
    grey_zone["Resistant Phenotype"]
)

print(summary.to_string())

print("\n--- STUDY, STANDARD, YEAR AND METHOD SUMMARY ---")

study_summary = pd.crosstab(
    [
        grey_zone["PubMed"],
        grey_zone["Testing Standard"],
        grey_zone["Testing Standard Year"]
    ],
    grey_zone["Laboratory Typing Method"]
)

print(study_summary.to_string())
