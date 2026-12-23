# Phase 2 — Methods, Evidence and Limitations

## Project question

Why do some *Escherichia coli* isolates show ciprofloxacin resistance without the expected QRDR substitutions, and how reliably can phenotype records be linked to genomic evidence?

The Phase 2 work investigates this question through a 20-isolate four-gene comparative pilot, a four-isolate ST73 case study, acquired-AMR screening, porin sequence comparison and a bounded phenotype provenance audit. It does not claim to identify a novel resistance mechanism.

## Evidence layers and cohort boundaries

The following datasets are distinct and must not be combined into a single denominator:

1. **BV-BRC phenotype dataset:** the larger phenotype collection and its data-quality/provenance investigation.
2. **Four-gene comparative pilot:** 20 isolates, originally selected as 10 resistant and 10 susceptible under the project phenotype labels.
3. **ST73 case study:** four isolates, one resistant and three susceptible, used for focused genomic comparison.
4. **Phenotype source audit:** two isolates, 562.99680 and 562.100264. This is not a full re-audit of all 20 pilot isolates.

The four ST73 isolates are all Achtman scheme ST73 and share the same seven called MLST loci. They were collected in Norway in 2011, 2012, 2015 and 2017.

## Four-gene comparative analysis

The four assessed loci were gyrA, gyrB, parC and parE, using the *E. coli* K-12 MG1655 reference framework.

The four ST73 isolates each had:
- Two observed gyrA substitutions: D678E and A828S.
- One gyrB substitution: E185D.
- One parC substitution: D475E.
- No detected QRDR substitutions in the corrected four-gene QRDR assessment.
- A partial parE candidate sequence, excluded from protein translation and not assessed for substitutions.

Thus, the variant-level table records four substitutions per isolate across three assessed genes. The substitutions are shared by the resistant isolate and all three susceptible ST73 comparators. They do not distinguish the resistant isolate from these susceptible lineage-matched comparators.

### Inherited summary field

The original 20-isolate cohort summary contains `total_substitutions = 3` for each of these ST73 isolates. Script 28 carries this field forward from that original cohort summary; it does not recalculate it from the four-gene variant table. The four-gene variant-level file independently contains four calls per ST73 isolate.

The derivation and precise scope of the inherited value of 3 have not been established here. It must not be presented as the four-gene variant total. Existing source tables and scripts have been preserved unchanged.

## Acquired antimicrobial resistance screening

AMRFinderPlus version 4.2.22 was run in an isolated Pixi environment (Pixi v0.87.0), using database release 2026-10-29.1, nucleotide assemblies, organism setting *Escherichia*, and four threads. The `--plus` option was not used.

Three ST73 isolate outputs contained no detected hits. Isolate 562.99387 contained five reported hits:
- sul1 — sulfonamide resistance
- aadA1 — aminoglycoside resistance (including streptomycin)
- blaSHV-1 — beta-lactam resistance
- tet(D) — tetracycline resistance
- qacEdelta1 — quaternary ammonium compound/biocide-associated determinant

The qacEdelta1 result is not described as an antibiotic-resistance determinant. The priority plasmid-mediated quinolone resistance targets screened in this interpretation (qnr families, aac(6')-Ib-cr, qepA and oqxAB) were not detected in these AMRFinderPlus outputs. “Not detected” does not establish biological absence.

The susceptible isolate 562.99387 has five reported acquired-AMR hits, whereas the resistant isolate 562.100264 has none detected in this run. These findings do not establish the mechanism of ciprofloxacin resistance and illustrate that the presence of acquired-AMR hits does not automatically explain the ciprofloxacin phenotype.

The AMRFinderPlus output checksums were verified against the saved SHA256SUMS.txt manifest.

## ompF and ompC sequence comparison

The reference sequences were extracted from the *E. coli* K-12 MG1655 complete genome, GenBank accession NC_000913.3:
- ompF: locus b0929, CDS 1089 bp, reference protein NP_415449.1, 362 amino acids.
- ompC: locus b2215, CDS 1104 bp, reference protein NP_416719.1, 367 amino acids.

BLAST-based searches of the four ST73 assemblies identified full-query-coverage best hits for both genes in all four isolates. Extracted candidate sequences were checked for reading-frame divisibility, internal stop codons and contig-edge proximity before protein comparison.

All four ompF protein alignments were identical to one another: 358 of 362 reference-alignment positions were identical, with four mismatches and no gap positions.

All four ompC protein alignments were also identical to one another: 340 of 367 reference-alignment positions were identical, with 27 mismatches and eight gap positions. The extracted sample proteins were 375 amino acids compared with the 367-amino-acid reference. The gap-position count is reported as an alignment observation; it is not interpreted here as a specific insertion event.

The four isolates therefore share the same ompF and ompC protein alignment profiles. No porin protein-sequence difference in this comparison distinguishes the resistant isolate from the susceptible ST73 comparators.

## Phenotype provenance audit

The bounded source audit compared two isolates with the relevant published NORM cohort sources and BV-BRC records.

Pöntinen et al. 2024 (PMID 38219757; DOI 10.1016/S2665-5247(23)00292-6) supplementary workbook data were examined, including the p1_Metadata and p8_MICs_NORM sheets. The NORM data use EUCAST version 13 (2023) interpretation.

For 562.100264 / ERR4037192 (ST73, 2015), Pöntinen reports resistant interpretation and a 6.0 mm disk-diffusion zone diameter. Gladstone et al. 2021 also records the isolate as resistant/non-susceptible. BV-BRC records a Resistant categorical label and a numeric value of 6.0 with unit mg/L, while its method is recorded as disk diffusion. The published source identifies the measurement as a zone diameter, not an MIC.

For 562.99680 / ERR4036809 (ST95, 2013), Pöntinen reports intermediate interpretation and a 22.0 mm disk-diffusion zone diameter, whereas Gladstone et al. 2021 records resistant/non-susceptible. BV-BRC records Resistant and a numeric value of 22.0 with unit mg/L, with disk diffusion as the method. The source disagreement is retained rather than resolved by assumption.

ENA crosswalks were recorded in the provenance audit. The two audit versions and their Markdown records are preserved in `phenotype_provenance/`.

The 562.99680 finding is separate from the four-isolate ST73 case study. In the 20-isolate pilot, excluding 562.99680 from the confirmed-resistant denominator would change the conditional QRDR-positive comparison from 8/10 to 8/9. This is only a sensitivity calculation based on the audited record; the other 18 pilot isolates were not re-audited against the Pöntinen workbook. It is not a full-cohort phenotype reclassification.

## Interpretation

The ST73 case study identifies one resistant isolate with no detected QRDR substitution in the assessed four-gene panel, but its four non-QRDR substitutions and porin protein profiles are shared with three susceptible ST73 comparators. Acquired-AMR screening also does not identify a simple ciprofloxacin-specific explanation in the resistant isolate.

These results demonstrate unresolved genotype–phenotype discordance within this small lineage-matched case study. They do not establish that the assessed genes are the only relevant loci or that no resistance mechanism is present.

## Limitations

- The ST73 comparison contains only four isolates from one sequence type.
- The four-gene pilot contains 20 isolates and is not suitable for population-level prevalence estimates or predictive performance claims.
- parE sequences were partial and not assessed in the four ST73 isolates.
- Protein sequence comparisons do not measure gene expression, protein abundance, localisation, membrane permeability or porin regulation.
- AMRFinderPlus results depend on the software, database release, input assemblies and detection thresholds; no hit is not proof of absence.
- The phenotype provenance audit covers two isolates, not the complete pilot cohort.
- Published source phenotype conflicts are retained transparently.
- The inherited `total_substitutions` field in the original cohort summary has a different and not fully established derivation from the four-gene variant-level count.
- Other mechanisms, including regulatory changes, efflux, unassessed loci, structural variation and experimental conditions, were not comprehensively tested.

## Reproducibility and preservation

The four provenance audit files were copied into the project and SHA-256 compared with their temporary source copies; all four pairs matched.

The AMRFinderPlus output manifest was verified successfully. The original scripts and result tables have been preserved. Intermediate BLAST database index files and the combined contig working file are retained as working artifacts and should not be treated as public-facing results.

## References

- Pöntinen AK et al. 2024. PMID 38219757. DOI: 10.1016/S2665-5247(23)00292-6.
- Gladstone RA et al. 2021. PMID 35544167. PMCID PMC7614948. DOI: 10.1016/S2665-5247(21)00031-8.
- *Escherichia coli* K-12 MG1655 reference genome. GenBank accession NC_000913.3.
