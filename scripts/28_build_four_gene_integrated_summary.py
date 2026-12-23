import pandas as pd

# Input files
cohort_file = "results/tables/pilot_20_genome_isolate_summary.csv"
translation_file = "results/tables/pilot_20_four_gene_translation_audit.csv"
variants_file = "results/tables/pilot_20_four_gene_amino_acid_variants.csv"
qrdr_file = "results/tables/pilot_20_four_gene_corrected_QRDR_summary.csv"

# Read Genome IDs as strings
cohort = pd.read_csv(cohort_file, dtype={"genome_id": str})
translation = pd.read_csv(translation_file, dtype={"genome_id": str})
variants = pd.read_csv(variants_file, dtype={"genome_id": str})
qrdr = pd.read_csv(qrdr_file, dtype={"genome_id": str})

genes = ["gyrA", "gyrB", "parC", "parE"]

# Validate cohort
assert len(cohort) == 20, "Expected 20 isolates."
assert cohort["genome_id"].nunique() == 20, "Duplicate cohort IDs found."
assert set(cohort["phenotype"]) == {"resistant", "susceptible"}

# Validate translation audit
assert len(translation) == 80, "Expected 80 isolate-gene assessments."
assert not translation.duplicated(["genome_id", "gene"]).any()
assert set(translation["gene"]) == set(genes)

# Count observed substitutions
variant_counts = (
    variants.groupby(["genome_id", "gene"])
    .size()
    .reset_index(name="substitution_count")
)

# Join counts to all 80 gene assessments
gene_table = translation.merge(
    variant_counts,
    on=["genome_id", "gene"],
    how="left"
)

# Only validated proteins can receive a zero substitution count
validated = gene_table["translation_status"] == "validated_translation"

gene_table.loc[validated, "substitution_count"] = (
    gene_table.loc[validated, "substitution_count"].fillna(0)
)

# Partial sequences remain missing, not zero
gene_table.loc[~validated, "substitution_count"] = pd.NA

gene_table["assessment_status"] = gene_table["translation_status"].map({
    "validated_translation": "complete_sequence_no_substitution",
    "excluded_partial_sequence": "partial_sequence_not_assessed"
})

gene_table.loc[
    gene_table["substitution_count"].fillna(0) > 0,
    "assessment_status"
] = "substitutions_detected"

# Check phenotype consistency
phenotype_check = gene_table.merge(
    cohort[["genome_id", "phenotype"]],
    on="genome_id",
    suffixes=("_audit", "_cohort")
)

assert (
    phenotype_check["phenotype_audit"]
    == phenotype_check["phenotype_cohort"]
).all(), "Phenotype mismatch detected."

# Create wide 20-row table
wide_parts = []

for gene in genes:
    subset = gene_table[gene_table["gene"] == gene][
        ["genome_id", "substitution_count", "assessment_status"]
    ].copy()

    subset = subset.rename(columns={
        "substitution_count": f"{gene}_substitution_count",
        "assessment_status": f"{gene}_assessment_status"
    })

    wide_parts.append(subset)

summary = cohort.merge(
    qrdr[
        ["genome_id", "recalculated_QRDR_substitutions",
         "recalculated_has_QRDR_substitution"]
    ],
    on="genome_id",
    how="left",
    validate="one_to_one"
)

for part in wide_parts:
    summary = summary.merge(
        part,
        on="genome_id",
        how="left",
        validate="one_to_one"
    )

# Final validation
assert len(summary) == 20
assert summary["genome_id"].nunique() == 20
assert len(gene_table) == 80
assert gene_table["assessment_status"].notna().all()

# Save outputs
long_output = "results/tables/pilot_20_four_gene_integrated_gene_assessments.csv"
wide_output = "results/tables/pilot_20_four_gene_integrated_isolate_summary.csv"

gene_table.to_csv(long_output, index=False)
summary.to_csv(wide_output, index=False)

print("\n===== INTEGRATION CHECK =====")
print("Isolates:", len(summary))
print("Gene assessments:", len(gene_table))
print("\nPhenotypes:")
print(summary["phenotype"].value_counts().to_string())

print("\nAssessment status by gene:")
print(
    pd.crosstab(
        gene_table["gene"],
        gene_table["assessment_status"]
    ).to_string()
)

print("\nQRDR status:")
print(
    pd.crosstab(
        summary["phenotype"],
        summary["recalculated_has_QRDR_substitution"]
    ).to_string()
)

print("\nSaved:")
print(long_output)
print(wide_output)
