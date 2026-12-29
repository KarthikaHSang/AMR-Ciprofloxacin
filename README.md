# Beyond QRDR: Comparative Genomic Investigation of Ciprofloxacin Resistance in *Escherichia coli*

An evidence-led investigation of ciprofloxacin phenotype records and selected genomic features in *E. coli*.


## Live interactive applications

| Application | Access |
|---|---|
| Interactive Scientific Evidence Explorer | [Launch Portfolio](https://karthikahsang.github.io/AMR-Ciprofloxacin/) |
| Interactive Analytical Dashboard | [Launch Dashboard](https://karthikahsang.github.io/AMR-Ciprofloxacin/dashboard.html) |

## Technical skills demonstrated

Python, pandas, SQL, SQLite, Biopython, BLAST, MAFFT,
MLST, AMRFinderPlus, Plotly, HTML, CSS, JavaScript,
Snakemake, GitHub Actions, automated regression testing,
comparative genomics and biological data auditing.

## Validated release results

| Metric | Value |
|---|---:|
| Original phenotype records | 16,789 |
| Unique genome IDs | 11,827 |
| Retained records | 16,302 |
| Pilot isolates | 20 |
| Gene assessments | 80 |
| Validated translations | 68 |
| Partial sequences not assessed | 12 |
| Substitution observations | 100 |
| Reconciled isolate summaries | 18 |
| Resistant-labelled QRDR-positive isolates | 8/10 |
| Susceptible-labelled QRDR-positive isolates | 0/10 |

The inherited substitution total of 78 was reconciled
against 100 variant-level observations. These are
observations across isolates, not unique substitution types.

## Reproducibility and automated validation

Recommended Python version: 3.11.

    python3 -m venv .venv-workflow
    source .venv-workflow/bin/activate
    python -m pip install -r requirements-workflow.txt
    python -m unittest discover -s tests -v
    snakemake --cores 1 --forceall

The workflow validates published evidence and reproduces
the reconciled isolate summary and validation report.

To rebuild the interactive applications:

    python scripts/31_build_dashboard.py --report build/amr_release/validation_report.json --output docs/index.html
    python scripts/32_build_landscape_dashboard.py --output docs/dashboard.html

GitHub Actions checks source integrity, regression tests,
repeat workflow execution and deterministic dashboard builds.

Full raw-data reproduction is not established because some
original datasets and intermediate inputs are not included.

## Research question

Why do some *E. coli* isolates show ciprofloxacin resistance without the expected quinolone-resistance-determining region (QRDR) substitutions, and how reliably can phenotype records be linked to genomic evidence?

## Project overview

This project combines four evidence layers:

1. **Phenotype-record audit:** a larger BV-BRC ciprofloxacin dataset, including missing values, duplicate records, conflicting labels and study/method provenance.
2. **Twenty-isolate comparative-genomics pilot:** analysis of `gyrA`, `gyrB`, `parC` and `parE` in 10 originally resistant and 10 originally susceptible isolates.
3. **Four-isolate ST73 case study:** topoisomerase variants, Achtman MLST, AMRFinderPlus screening and outer-membrane porin sequence comparisons.
4. **Publication-source phenotype audit:** two isolates checked against published surveillance data, used for a conditional sensitivity analysis—not a full reclassification of the 20-isolate cohort.

This is an exploratory comparative investigation. It does not establish a novel resistance mechanism, prove that a particular variant causes resistance, or demonstrate that a resistance determinant is absent from an isolate.

## Main findings

### Phenotype provenance

The initial BV-BRC export contained 16,789 data rows and 11,827 unique Genome IDs. It included missing phenotype values, duplicate records and genomes with conflicting categorical results. The documented cleaning workflow excluded 487 records and retained 16,302.

A subset of 2,733 genome identifiers was investigated for sequencing-run and metadata links. SRA mapping was complete for this subset, but metadata repair did not recover populated `assembly_accession` values.

Two pilot-isolate records were checked against published surveillance sources:

- **562.99680 (ERR4036809; ST95):** the Pöntinen source reports an intermediate interpretation and a 22.0 mm disk-diffusion zone, while other records contain resistant labels. It is treated as phenotype-discordant and is not counted as confirmed resistant in the conditional sensitivity calculation.
- **562.100264 (ERR4037192; ST73):** the Pöntinen source reports resistance and a 6.0 mm zone diameter.

A zone diameter is not an MIC. The BV-BRC export contains separate categorical and numeric records; their recorded values and method fields are preserved rather than reinterpreted.

The QRDR-positive proportion among originally labelled resistant isolates is 8/10. If 562.99680 is excluded from the confirmed-resistant denominator following the source audit, the conditional calculation is 8/9. Only two of the 20 pilot isolates received this isolate-level publication audit. The other 18 were not independently re-audited. Therefore, 8/9 is a sensitivity calculation, not a complete cohort reclassification.

### Twenty-isolate, four-gene pilot

The pilot examined `gyrA`, `gyrB`, `parC` and `parE`.

- 80 gene-level BLAST assessments; no duplicate genome/gene pairs.
- `gyrA`, `gyrB` and `parC` had 100% query coverage.
- `parE` mean query coverage was 99.4%; 12 partial candidates were marked **not assessed**, not treated as complete sequences.
- 68 translations passed the translation audit; 12 partial sequences were not assessed.
- 100 amino-acid substitutions were recorded: 42 in `gyrA`, 17 in `gyrB`, 36 in `parC` and 5 in `parE`.
- 18 of 20 isolates had at least one recorded substitution.
- QRDR substitutions were observed in 8/10 originally resistant isolates and 0/10 originally susceptible isolates.

The absence of a called QRDR substitution does not prove that an isolate has no fluoroquinolone-resistance mechanism. Substitutions outside the QRDR are observations, not evidence of causality.

### Four-isolate ST73 case study

The case study contains one originally resistant isolate (562.100264) and three originally susceptible isolates (562.99195, 562.99387 and 562.100832). All four were assigned Achtman ST73 and shared the seven reported MLST locus calls.

All four had the same four reported amino-acid substitutions:

- `gyrA`: A828S and D678E
- `gyrB`: E185D
- `parC`: D475E

All four had zero called QRDR substitutions. `parE` was partial and not assessed. These shared substitutions do not distinguish the resistant isolate from the susceptible comparison isolates in this small case study.

AMRFinderPlus reported five hits in isolate 562.99387 (`sul1`, `aadA1`, `blaSHV-1`, `tet(D)` and `qacEdelta1`). The other three result files contained headers without reported hits. `qacEdelta1` is associated with quaternary-ammonium/biocide resistance and should not be described as an antibiotic-resistance gene. A header-only result does not prove that unreported or unrecognised determinants are absent.

The porin comparison found no `ompF` or `ompC` protein-sequence difference that distinguished the resistant isolate from the three susceptible comparison isolates. This does not test expression, abundance, localisation, regulation or functional permeability. The `ompC` alignment contained 27 mismatches and 8 gap positions relative to the reference alignment; these are alignment observations, not a claim of a 27-amino-acid insertion. The `ompF` comparison contained four mismatches and no gap positions.


## Repository contents

```text
.
├── README.md
├── RELEASE_PROVENANCE.md
├── requirements.txt
├── .gitignore
├── scripts/                         # Analysis scripts 01–29
├── results/tables/                  # Curated pilot outputs
├── mlst_environment/                # Pixi manifest and lockfile
└── investigations/phase2_discordant/
    ├── PHASE2_METHODS_AND_LIMITATIONS.md
    ├── st73_integrated_evidence.csv
    ├── phenotype_provenance/
    ├── amrfinder_st73/
    └── porin_analysis/
```

## Data availability and scope

This release contains selected analysis outputs, not the complete raw datasets or all downloaded genome assemblies. The 20-isolate comparison is a small exploratory pilot, not a representative population sample. The four-isolate ST73 analysis is a focused case study. The phenotype provenance review covers two selected isolates and is not a complete source-level re-audit of all 20 pilot isolates.

Raw datasets and large intermediate files are excluded. Some workflows therefore require input datasets, reference sequences, external databases or intermediate files that are not distributed here.

## Software and reproducibility

Python package versions are recorded in `requirements.txt`. Separate Pixi environments document the MLST and AMRFinderPlus environments.

Create and activate a Python environment, then install the listed dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Additional command-line tools, including BLAST+ and MAFFT, must be installed separately where required. Installing the Python requirements alone does not reproduce every result from scratch.

## Limitations

- The 20-isolate pilot is small and cannot support population prevalence estimates or broad causal claims.
- Phenotype records can contain missing values, duplicates, conflicting categories and source-specific interpretation differences.
- Partial gene sequences are treated as not assessed, not as evidence that substitutions are absent.
- Protein-sequence comparisons do not measure expression, abundance, localisation or functional activity.
- Failure to detect a resistance determinant does not prove its absence.
- These exploratory analyses do not establish a novel ciprofloxacin resistance mechanism.
- Predictive modelling is not presented as a validated result.

Further methodological detail is provided in `investigations/phase2_discordant/PHASE2_METHODS_AND_LIMITATIONS.md`.

## Key references and resources

- Pöntinen et al. (2024). DOI: `10.1016/S2666-5247(23)00292-6`. PMID: 38219757.
- Gladstone et al. (2021). DOI: `10.1016/S2666-5247(21)00031-8`. PMID: 35544167. PMCID: PMC7614948.
- *Escherichia coli* K-12 MG1655 reference genome: NCBI accession `NC_000913.3`.

Consult the original publications and source databases for their data, methods, interpretation and applicable terms of use.

## Project status

The curated release includes the original comparative
genomics investigation, reconciled evidence summaries,
Snakemake workflow, automated validation and two
interactive applications.

## Licence and reuse

The original code in `scripts/` is licensed under the MIT License (see `LICENSE`). This licence does not apply to source-derived datasets, publication-derived materials, reference sequences or third-party software, which remain subject to their respective owners’ terms and licences. No separate licence is granted for those materials.


## Release documentation

- [Validated analytical report](release/validation_report.json)
- [Reconciled isolate summary](release/reconciled_isolate_summary.csv)
- [Original documentation](provenance/original/README.md)
- [Original checksum manifest](provenance/original/SHA256SUMS.txt)
- [Changelog](CHANGELOG.md)
- [Academic citation](CITATION.cff)
- [Plotly licence](docs/PLOTLY-LICENSE.txt)

The active checksum manifest preserves the original
README checksum using its archived copy.
