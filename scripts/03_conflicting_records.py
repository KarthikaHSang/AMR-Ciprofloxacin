import pandas as pd

FILE = "data/raw/ecoli_ciprofloxacin_lab_batch01.csv"

df = pd.read_csv(FILE, dtype=str)

df.columns = df.columns.str.strip()

df["Resistant Phenotype"] = (
    df["Resistant Phenotype"].str.strip().str.capitalize()
)

# Identify genomes with multiple reported phenotypes
phenotype_counts = (
    df.dropna(subset=["Resistant Phenotype"])
      .groupby("Genome ID")["Resistant Phenotype"]
      .nunique()
)

conflicting_genomes = phenotype_counts[
    phenotype_counts > 1
].index

# Extract all records for those genomes
conflicting_records = df[
    df["Genome ID"].isin(conflicting_genomes)
]

# Select useful columns
columns_to_show = [
    "Genome ID",
    "Genome Name",
    "Resistant Phenotype",
    "Measurement",
    "Measurement Sign",
    "Measurement Value",
    "Measurement Unit",
    "Laboratory Typing Method",
    "Testing Standard",
    "Testing Standard Year",
    "PubMed"
]

print("\n--- CONFLICTING RECORDS ---")

print(
    conflicting_records[columns_to_show]
    .sort_values("Genome ID")
    .to_string(index=False)
)

print("\nTotal conflicting records:", len(conflicting_records))

print("\n--- TYPES OF PHENOTYPE DISAGREEMENT ---")

conflict_summary = (
    df[df["Genome ID"].isin(conflicting_genomes)]
    .dropna(subset=["Resistant Phenotype"])
    .groupby("Genome ID")["Resistant Phenotype"]
    .agg(lambda x: " / ".join(sorted(set(x))))
)

print(conflict_summary.value_counts())

print("\n--- CONFLICTS BY STUDY ---")

print(
    conflicting_records.groupby("PubMed", dropna=False)
    ["Genome ID"]
    .nunique()
    .sort_values(ascending=False)
)

print("\n--- CONFLICTS BY LABORATORY METHOD ---")

print(
    conflicting_records["Laboratory Typing Method"]
    .value_counts(dropna=False)
)

print("\n--- CONFLICTS BY TESTING STANDARD ---")

print(
    conflicting_records["Testing Standard"]
    .value_counts(dropna=False)
)

print("\n--- GENOME-LEVEL CONFLICT INVESTIGATION ---")

for genome in conflicting_genomes:

    subset = conflicting_records[
        conflicting_records["Genome ID"] == genome
    ]

    print("\nGenome:", genome)

    print(
        subset[
            [
                "Resistant Phenotype",
                "Measurement",
                "Measurement Sign",
                "Measurement Value",
                "Measurement Unit",
                "Laboratory Typing Method",
                "Testing Standard",
                "PubMed"
            ]
        ].to_string(index=False)
    )