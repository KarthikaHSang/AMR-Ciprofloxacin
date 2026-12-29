import sys
from pathlib import Path

OUT = config.get("output_dir", "build/amr_release")

SOURCE_FILES = [
    line.split(maxsplit=1)[1].removeprefix("*")
    for line in Path("SHA256SUMS.txt").read_text().splitlines()
    if line.strip()
]

rule validate_release:
    input:
        f"{OUT}/validation_report.json",
        f"{OUT}/reconciled_isolate_summary.csv"

rule reconcile_evidence:
    input:
        manifest="SHA256SUMS.txt",
        evidence=SOURCE_FILES,
        validator="scripts/30_validate_release_evidence.py"
    output:
        report=f"{OUT}/validation_report.json",
        summary=f"{OUT}/reconciled_isolate_summary.csv"
    params:
        python=sys.executable,
        out=OUT
    shell:
        "{params.python:q} {input.validator:q} "
        "--output-dir {params.out:q}"
