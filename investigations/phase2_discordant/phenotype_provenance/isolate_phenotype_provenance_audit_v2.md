# Isolate-level ciprofloxacin phenotype provenance audit

## Purpose

This supplementary audit records source-specific phenotype interpretations
for two isolates in the 20-genome pilot. It does not modify the original
BV-BRC phenotype labels, SQLite database, scripts, or baseline analysis outputs.

## Isolate-level comparison

| Genome ID | ENA run | ST | Gladstone 2021 NORM | Pöntinen 2024 NORM |
|---|---|---|---|---|
| 562.99680 | ERR4036809 | ST95 | R / NS | I; 22 mm zone diameter |
| 562.100264 | ERR4037192 | ST73 | R / NS | R; 6 mm zone diameter |

The isolate matches were established using ENA run accessions and sample metadata.

## Gladstone et al. (2021)

- DOI: `10.1016/S2666-5247(21)00031-8`
- PMID: `35544167`
- Supplementary workbook: `gladstone_2021_appendix2.xlsx`
- Sheet: `NORM`
- Both isolates have `Ciprofloxacin_SIR=R` and `Ciprofloxacin_NS=NS`.

## Pöntinen et al. (2024)

- DOI: `10.1016/S2666-5247(23)00292-6`
- PMID: `38219757`
- Supplementary workbook: `mmc1.xlsx`
- Relevant sheets: `p1_Metadata` and `p8_MICs_NORM`
- Measurement: `Sonediameter`, a disk-diffusion zone diameter in millimetres.
- NORM records use EUCAST v13 2023.

## BV-BRC numeric-record caveat

For each isolate, BV-BRC contains a categorical resistant record and a
separate numeric record. The numeric values are 22.0 and 6.0, with the
unit recorded as `mg/L` and the laboratory method recorded as `Disk diffusion`.

The Pöntinen supplementary data identifies the corresponding measurements
as disk-diffusion zone diameters in millimetres. The reason for the BV-BRC
numeric unit label is not established in this audit. The original BV-BRC
unit is therefore preserved literally rather than silently corrected.

## Project handling decision

Both isolates retain their original BV-BRC `Resistant` labels in the project.
The Pöntinen interpretation for isolate 562.99680 is recorded separately as
Intermediate (`I`).

This two-isolate audit is not a complete reclassification of the 20-isolate
cohort. Any sensitivity analysis must state which source interpretation it
uses and must retain the assumptions and limitations of the comparison.

## Scope and limitations

- This is a two-isolate source reconciliation, not a full cohort re-review.
- The 2021 and 2024 source interpretations are retained separately.
- The audit does not establish why the BV-BRC numeric unit differs from the
  physical measurement type identified in the Pöntinen supplement.
- These phenotype records alone do not establish the cause of resistance.
