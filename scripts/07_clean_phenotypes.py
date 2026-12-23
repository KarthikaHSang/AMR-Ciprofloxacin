import pandas as pd
from pathlib import Path

# Define project paths
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"

# Load phenotype dataset
input_file = DATA_DIR / "raw" / "ecoli_ciprofloxacin_lab_batch01.csv"

df = pd.read_csv(
    input_file,
    dtype={"Genome ID": "string"}
)


print("\n--- ORIGINAL DATASET ---")
print("Total records:", len(df))
print("Unique genomes:", df["Genome ID"].nunique())
print("\nPhenotype distribution:")
print(df["Resistant Phenotype"].value_counts(dropna=False))

print("\n--- GENOME RECORD ANALYSIS ---")

genome_counts = df["Genome ID"].value_counts()

print("Genomes with multiple records:",
      (genome_counts > 1).sum())

print("Maximum records per genome:",
      genome_counts.max())

print("\nRecords per genome:")
print(genome_counts.value_counts().sort_index())

#Investigaet the genomes with 116 records


# Identify genomes with unusually high record counts

print("\n--- GENOMES WITH MOST RECORDS ---")

top_genomes = genome_counts.head(10)

print(top_genomes)

# Inspect the genome with the highest number of records
largest_genome = genome_counts.index[0]

print("\n--- LARGEST GENOME INSPECTION ---")
print("Genome ID:", largest_genome)

largest_records = df[df["Genome ID"] == largest_genome]

print("\nPhenotype distribution:")
print(largest_records["Resistant Phenotype"].value_counts(dropna=False))

print("\nLaboratory methods:")
print(largest_records["Laboratory Typing Method"].value_counts(dropna=False))

print("\nTesting standards:")
print(largest_records["Testing Standard"].value_counts(dropna=False))

print("\nTesting standard years:")
print(largest_records["Testing Standard Year"].value_counts(dropna=False))

#Inspect the actual MIC measurements 


print("\n--- MIC MEASUREMENT INSPECTION ---")

columns_to_inspect = [
    "Genome ID",
    "Resistant Phenotype",
    "Measurement",
    "Measurement Sign",
    "Measurement Value",
    "Measurement Unit",
    "Source",
    "PubMed"
]

print(largest_records[columns_to_inspect].to_string(index=False))

print("\n--- UNIQUE MIC VALUES ---")

print(
    largest_records.groupby(
        ["Measurement", "Measurement Sign",
         "Measurement Value", "Measurement Unit"],
        dropna=False
    ).size().sort_values(ascending=False)
)
#Investigating all of 116 records by MIC and source

print("\n--- HIGH-RECORD GENOME INVESTIGATION ---")

# Inspect the five genomes with the most records
top_5_ids = genome_counts.head(5).index

for genome_id in top_5_ids:

    subset = df[df["Genome ID"] == genome_id]

    print(f"\nGenome ID: {genome_id}")
    print("Total records:", len(subset))

    print("\nPhenotypes:")
    print(subset["Resistant Phenotype"].value_counts(dropna=False))

    print("\nPubMed studies:")
    print(subset["PubMed"].value_counts(dropna=False))

    print("\nMIC measurements:")
    print(
        subset.groupby(
            ["Measurement", "Measurement Sign",
             "Measurement Unit"],
            dropna=False
        ).size().sort_values(ascending=False).head(10)
    )

#Inspect the study metadata


print("\n--- STUDY 36165686 METADATA ---")

study_records = df[df["PubMed"].astype(str) == "36165686"]

metadata_columns = [
    "Genome ID",
    "Antibiotic",
    "Measurement",
    "Measurement Sign",
    "Measurement Value",
    "Measurement Unit",
    "Laboratory Typing Method",
    "Laboratory Typing Method Version",
    "Laboratory Typing Platform",
    "Vendor",
    "Testing Standard",
    "Testing Standard Year",
    "Evidence",
    "Source",
    "PubMed"
]

for column in metadata_columns:
    if column in study_records.columns:
        print(f"\n{column}:")
        print(study_records[column].value_counts(dropna=False).head(15))



print("\n--- STUDY GENOME IDENTITY CHECK ---")

study_records = df[
    df["PubMed"].astype(str) == "36165686"
].copy()

print("Total study records:", len(study_records))
print("Unique Genome IDs:", study_records["Genome ID"].nunique())

# Inspect genome names
if "Genome Name" in study_records.columns:

    print("\nUnique Genome Names:")
    print(study_records["Genome Name"].nunique())

    print("\nMost frequent Genome Names:")
    print(study_records["Genome Name"].value_counts().head(15))

# Inspect repeated genome IDs
print("\nGenome IDs with most records:")
print(
    study_records["Genome ID"]
    .value_counts()
    .head(15)
)

# Check exact duplicate rows
print("\nExact duplicate rows:")
print(study_records.duplicated().sum())

# Check whether repeated records have different MIC measurements
print("\nUnique MIC measurements per genome:")

mic_variation = (
    study_records.groupby("Genome ID")["Measurement"]
    .nunique()
)

print(mic_variation.value_counts().sort_index())


print("\n--- CIPROFLOXACIN MIC BY SEQUENCE TYPE ---")

study_records = df[
    df["PubMed"].astype(str) == "36165686"
].copy()

study_records["Sequence_Type"] = (
    study_records["Genome Name"]
    .str.extract(r"Escherichia coli (\d+)", expand=False)
)

mic_by_st = (
    study_records
    .groupby(["Sequence_Type", "Measurement"])
    .size()
    .unstack(fill_value=0)
)

print(mic_by_st.head(15))


REP_REASON = (
    "isolate-level identity cannot be resolved from the "
    "phenotype export (study 36165686)"
)


# --------------------------------------------------
# VERSION 3: CLEAN PHENOTYPE DATA
# --------------------------------------------------

print("\n--- VERSION 3: PHENOTYPE CLEANING ---")

# Make a fresh copy of the original dataset
clean_df = df.copy()

# Preserve Genome IDs as text
clean_df["Genome ID"] = clean_df["Genome ID"].astype("string")

# Identify records from study 36165686
study_mask = clean_df["PubMed"].astype(str) == "36165686"

# Identify the four ST-style records with missing study provenance
st_style_mask = (
    clean_df["Genome Name"]
    .astype("string")
    .str.fullmatch(r"Escherichia coli \d+", na=False)
)

unknown_provenance_mask = (
    st_style_mask
    & clean_df["PubMed"].isna()
)

# Mark records that should not be used for genome-level
# genotype–phenotype matching
clean_df["Exclusion Reason"] = pd.NA

clean_df.loc[study_mask, "Exclusion Reason"] = REP_REASON

clean_df.loc[
    unknown_provenance_mask,
    "Exclusion Reason"
] = "ST-style genome name; study provenance unavailable"

# Separate excluded records from retained records
excluded_df = clean_df[
    clean_df["Exclusion Reason"].notna()
].copy()

retained_df = clean_df[
    clean_df["Exclusion Reason"].isna()
].copy()

# --------------------------------------------------
# ATTRITION SUMMARY
# --------------------------------------------------

print("\n--- CLEANING ATTRITION ---")

print("Original records:", len(clean_df))
print("Excluded records:", len(excluded_df))
print("Retained records:", len(retained_df))

print("\nExcluded by reason:")
print(excluded_df["Exclusion Reason"].value_counts())

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------

from pathlib import Path

results_dir = BASE_DIR / "results" / "tables"
results_dir.mkdir(parents=True, exist_ok=True)

retained_df.to_csv(
    results_dir / "phenotypes_retained.csv",
    index=False
)

excluded_df.to_csv(
    results_dir / "phenotypes_excluded.csv",
    index=False
)


# STUDY-SPECIFIC ST / MIC EXPORT


st_mic_df = clean_df.loc[study_mask].copy()

# Extract sequence type from Genome Name
st_mic_df["Sequence_Type"] = (
    st_mic_df["Genome Name"]
    .astype("string")
    .str.extract(
        r"Escherichia coli\s+(\d+)",
        expand=False
    )
)

# Save original 483 observations
st_mic_df.to_csv(
    results_dir / "st_mic_excluded_study.csv",
    index=False
)

print("\n--- STUDY ST/MIC EXPORT ---")
print("Total observations:", len(st_mic_df))
print("Unique sequence types:", st_mic_df["Sequence_Type"].nunique())
print("Missing sequence types:", st_mic_df["Sequence_Type"].isna().sum())

print("\nMost frequent sequence types:")
print(
    st_mic_df["Sequence_Type"]
    .value_counts()
    .head(15)
)


#Genome ID preservation

df = pd.read_csv(
    input_file,
    dtype={"Genome ID": "string"}
)





# --------------------------------------------------
# TABLEAU SUMMARY: SEQUENCE TYPE AND MIC
# --------------------------------------------------

print("\n--- TABLEAU ST/MIC SUMMARY ---")

# Work from all 483 study observations
tableau_df = st_mic_df.copy()

# Preserve MIC categories exactly as reported
tableau_df["MIC_Category"] = (
    tableau_df["Measurement"]
    .astype("string")
    .str.strip()
)

# Keep observations without an extracted ST
tableau_df["Sequence_Type"] = (
    tableau_df["Sequence_Type"]
    .fillna("Unknown ST")
)

# Count observations for each ST and MIC category
st_mic_long = (
    tableau_df
    .groupby(
        ["Sequence_Type", "MIC_Category"],
        dropna=False
    )
    .size()
    .reset_index(name="Observation_Count")
)

# Sort sequence types by total observations
st_totals = (
    st_mic_long
    .groupby("Sequence_Type")["Observation_Count"]
    .sum()
    .sort_values(ascending=False)
)

st_mic_long["ST_Total"] = (
    st_mic_long["Sequence_Type"].map(st_totals)
)

st_mic_long = st_mic_long.sort_values(
    ["ST_Total", "Sequence_Type", "MIC_Category"],
    ascending=[False, True, True]
)

# Explicit MIC category order.
# Censored measurements remain separate from exact values.
mic_order = [
    "<=0.015",
    "0.03",
    "<=0.06",
    "0.06",
    "0.12",
    "0.25",
    "0.5",
    "1",
    ">4",
    "8",
    "16",
    ">16"
]

# Save long-format data
st_mic_long.to_csv(
    results_dir / "st_mic_by_sequence_type_long.csv",
    index=False
)

# Create wide-format summary
st_mic_wide = (
    st_mic_long
    .pivot(
        index="Sequence_Type",
        columns="MIC_Category",
        values="Observation_Count"
    )
    .fillna(0)
)

# Reorder MIC columns
available_mics = [
    mic for mic in mic_order
    if mic in st_mic_wide.columns
]

st_mic_wide = st_mic_wide[available_mics]

# Add total observations per ST
st_mic_wide["Total_Observations"] = (
    st_mic_wide.sum(axis=1)
)

# Sort largest ST groups first
st_mic_wide = st_mic_wide.sort_values(
    "Total_Observations",
    ascending=False
)

st_mic_wide.to_csv(
    results_dir / "st_mic_by_sequence_type.csv"
)

print("Total observations:", st_mic_long["Observation_Count"].sum())
print("Sequence-type groups:", st_mic_long["Sequence_Type"].nunique())

print("\nObservations by sequence type:")
print(st_totals.head(15))

print("\nUnknown ST observations:")
print(
    st_mic_long.loc[
        st_mic_long["Sequence_Type"] == "Unknown ST",
        "Observation_Count"
    ].sum()
)

print("\nSaved Tableau summaries.")


study_mask = clean_df["PubMed"].astype(str) == "36165686"
unknown_provenance_mask = (
    st_style_mask
    & clean_df["PubMed"].isna()
)
