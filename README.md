# Beyond QRDR

An interactive comparative-genomics evidence explorer for ciprofloxacin resistance in *Escherichia coli*.

## Project overview

This project explores four-gene sequence variation, QRDR substitutions, phenotype provenance and a focused ST73 comparison in a 20-isolate *E. coli* pilot cohort.

The dashboard is an exploratory evidence tool, not a predictive model or a causal analysis.

## Dashboard contents

1. Four-gene isolate matrix (`gyrA`, `gyrB`, `parC`, `parE`).
2. Isolate inspector with phenotype metadata and sequence findings.
3. Four-gene variant-position map, sequence completeness and recurrent substitutions.
4. Original and conditional QRDR sensitivity comparisons.
5. Focused four-isolate ST73 comparison.
6. BV-BRC phenotype audit context.

## Pilot scope

- 20 isolates: 10 resistant-labelled and 10 susceptible-labelled.
- 80 gene assessments and 100 amino-acid substitution records.
- 53 substitution detections.
- 15 complete-sequence assessments with no detected substitution.
- 12 partial sequences not assessed; all are `parE`.

The original QRDR comparison identified substitutions in 8/10 resistant-labelled isolates. The conditional comparison is 8/9, excluding isolate `562.99680` because Pöntinen 2024 classified it as intermediate (22 mm), not susceptible.

The ST73 comparison is a focused case study, not an independent validation cohort. Shared substitutions do not establish the cause of phenotype differences. Phenotype audit metrics are record-level counts, not the 20-isolate pilot denominator.

## Run locally

Keep `index.html` and `plotly-4.1.1.min.js` in the same directory. Run:

```bash
python3 -m http.server 8000
```

Then visit http://localhost:8000.

## Scientific limitations

Partial sequences are marked not assessed, not as having zero substitutions. The project does not claim that any individual substitution causes ciprofloxacin resistance. The original BV-BRC export is not included.
