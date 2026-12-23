# Isolate-level ciprofloxacin phenotype provenance audit

## Purpose

This is a supplementary provenance record for two isolates in the 20-genome pilot.
It keeps source-specific phenotype interpretations visible without changing the
project's existing BV-BRC phenotype labels or baseline analysis.

## Isolate-level comparison

| Genome ID | ENA run | ST | Gladstone 2021 NORM | Pöntinen 2024 NORM |
|---|---|---|---|---|
| 562.99680 | ERR4036809 | ST95 | R / NS | I; 22 mm zone diameter |
| 562.100264 | ERR4037192 | ST73 | R / NS | R; 6 mm zone diameter |

Both records were matched using their ENA run accessions and sample metadata.

## Source details

### Gladstone et al. (2021)

- DOI: `10.1016/S2666-5247(21)00031-8`
- PMID: `35544167`
- Supplementary workbook: `gladstone_2021_appendix2.xlsx`
- Sheet: `NORM`
- Both isolates have `Ciprofloxacin_SIR=R` and `Ciprofloxacin_NS=NS`.

### Pöntinen et al. (2024)

- DOI: `10.1016/S2666-5247(23)00292-6`
- PMID: `38219757`
- Supplementary workbook: `mmc1.xlsx`
- Relevant sheets: `p1_Metadata` and `p8_MICs_NORM`
- The measurement is `Sonediameter` (disk-diffusion zone diameter, mm).
- The NORM records use EUCAST v13 2023.

## BV-BRC record caveat

For each isolate, BV-BRC contains a categorical resistant record and a separate
numeric record. The numeric record gives 22.0 or 6.0 with unit `mg/L`, while
the laboratory method is listed as disk diffusion.

The Pöntinen supplementary data identifies the corresponding physical
measurement as a disk-diffusion zone diameter in millimetres. The reason for
the BV-BRC numeric unit label is not established here; it is retained literally
rather than silently corrected.

## Project handling decision

Both isolates retain their existing BV-BRC `Resistant` labels in the project.
The Pöntinen interpretation for 562.99680 is recorded as an I result, but this
audit does not alter the SQLite database, scripts, original phenotype tables,
or baseline variant outputs.

Any later sensitivity analysis must explicitly identify which source
interpretation it uses and must not present this two-isolate audit as a
complete reclassification of the 20-isolate cohort.

## Scope and limitations

- This is a two-isolate source reconciliation, not a full cohort re-review.
- The 2021 and 2024 source interpretations are retained separately.
- No causal conclusion about resistance mechanisms follows from these
  phenotype records alone.
