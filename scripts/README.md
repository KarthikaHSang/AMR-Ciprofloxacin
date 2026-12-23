# Scripts inventory

This repository contains 29 numbered scripts documenting the project's
phenotype audit, data preparation, genome retrieval, pilot analyses,
four-gene comparative analysis, and Achtman MLST workflow.

## Workflow overview

- **01–08:** Phenotype record inspection, conflict and grey-zone audits,
  phenotype cleaning, and SQLite database construction.
- **09–16:** Genome metadata retrieval, resistance-gene screening, and
  early pilot gene extraction, translation, comparison, and validation.
- **17–22:** Two-gene pilot genome BLAST, extraction, translation,
  protein alignment, comparison, and QRDR codon validation.
- **23–28:** Four-gene pilot BLAST, extraction, translation validation,
  protein alignment, variant comparison, and integrated summary.
- **29:** Achtman MLST analysis of the 20-isolate pilot cohort.

## Reproducibility and input availability

The scripts document the analysis workflow but are not all independently
rerunnable from this release alone. Some require original BV-BRC exports,
local databases, genome assemblies, or intermediate files that are not
distributed in the repository.

In particular, `28_build_four_gene_integrated_summary.py` reads four
tables. Three are present in the release, but its expected input
`results/tables/pilot_20_four_gene_corrected_QRDR_summary.csv` is absent.
Consequently, Script 28 cannot be rerun unchanged from the released files.

The curated integrated outputs are already included under
`results/tables/`. Their presence should not be interpreted as a claim
that every upstream workflow can be reproduced from the release alone.
