import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def replace_once(text, old, new):
    require(text.count(old) == 1,
            f"Unexpected template structure: {old}")
    return text.replace(old, new, 1)

def build(report_path, output):
    report = json.loads(report_path.read_text())

    require(report["status"] == "PASS",
            "Validation report has not passed")

    template = (
        ROOT / "dashboard/index.template.html"
    ).read_text()

    match = re.search(r"\bconst\s+D\s*=\s*", template)

    require(match is not None,
            "Embedded dashboard data not located")

    data, _ = json.JSONDecoder().raw_decode(
        template[match.end():]
    )

    variants = read(TABLES /
        "pilot_20_four_gene_amino_acid_variants.csv")

    assessments = read(TABLES /
        "pilot_20_four_gene_integrated_gene_assessments.csv")

    isolates = read(TABLES /
        "pilot_20_four_gene_integrated_isolate_summary.csv")

    def variant_counts(rows):
        return Counter(
            (str(r["genome_id"]), r["gene"])
            for r in rows
        )

    def assessment_states(rows):
        return {
            (str(r["genome_id"]), r["gene"]):
            r["assessment_status"]
            for r in rows
        }

    def phenotype_labels(rows):
        return {
            str(r["genome_id"]): r["phenotype"]
            for r in rows
        }

    require(
        len(data["variants"]) == len(variants) == 100
        and variant_counts(data["variants"]) ==
            variant_counts(variants),
        "Dashboard substitution counts disagree"
    )

    require(
        len(data["genes"]) == len(assessments) == 80
        and assessment_states(data["genes"]) ==
            assessment_states(assessments),
        "Dashboard assessment states disagree"
    )

    require(
        len(data["isolates"]) == len(isolates) == 20
        and phenotype_labels(data["isolates"]) ==
            phenotype_labels(isolates),
        "Dashboard phenotype labels disagree"
    )

    require(
        report["observed_substitutions"] == len(variants),
        "Validated substitution total disagrees"
    )

    require(
        report["gene_substitution_counts"] ==
        dict(Counter(r["gene"] for r in variants)),
        "Validated gene totals disagree"
    )

    print("PASS: Embedded variant counts")
    print("PASS: Embedded gene assessments")
    print("PASS: Embedded isolate phenotypes")

    metrics = [
        (report["pilot_isolates"], "Pilot isolates"),
        (report["gene_assessments"], "Gene assessments"),
        (report["observed_substitutions"],
         "Substitution observations"),
        (report["validated_translations"],
         "Validated translations"),
        (report["partial_sequences_not_assessed"],
         "Not assessed"),
        (report["reconciled_isolates"],
         "Reconciled summaries"),
    ]

    cards = "".join(
        f'<div class="kpi"><strong>{value:,}</strong>'
        f'<span>{label}</span></div>'
        for value, label in metrics
    )

    maximum = max(
        report["gene_substitution_counts"].values()
    )

    bars = ""

    for gene in ("gyrA", "gyrB", "parC", "parE"):
        count = report["gene_substitution_counts"][gene]
        width = 100 * count / maximum

        bars += (
            '<div class="amr-bar-row">'
            f'<strong>{gene}</strong>'
            '<div class="amr-bar-track">'
            f'<div class="amr-bar" style="width:{width:.2f}%">'
            '</div></div>'
            f'<strong>{count}</strong></div>'
        )

    overview = f"""
<section class="card full" id="validated-overview">
  <h2>Validated analytical overview</h2>
  <p class="muted">
    Four-gene comparative pilot · Published evidence validation
  </p>
  <div class="amr-overview-kpis">{cards}</div>

  <div class="amr-overview-grid">
    <div>
      <h3>Observed substitutions by gene</h3>
      {bars}
    </div>
    <div>
      <h3>Sequence assessment</h3>
      <div class="amr-quality">
        <span style="width:85%">85% validated</span>
        <span style="width:15%">15%</span>
      </div>
      <p>68 validated translations · 12 not assessed</p>

      <h3>Recorded phenotype groups</h3>
      <p>QRDR observations in resistant-labelled isolates:
      {report["qrdr_positive_resistant"]}/10</p>
      <p>QRDR observations in susceptible-labelled isolates:
      {report["qrdr_positive_susceptible"]}/10</p>
    </div>
  </div>

  <p class="note">
    Observations are counted across isolates, not unique
    substitution types. The inherited summary total of
    {report["legacy_substitutions"]} was reconciled to
    {report["observed_substitutions"]}. Partial sequences are
    not treated as zero. No causal or clinical prediction claims.
  </p>
</section>
"""

    css = """
<style id="amr-validated-overview-css">
.amr-overview-kpis {
  display:grid;
  grid-template-columns:repeat(6,minmax(0,1fr));
  gap:12px;
  margin:18px 0;
}
.amr-overview-grid {
  display:grid;
  grid-template-columns:1fr 1fr;
  gap:30px;
  padding:12px 0;
}
.amr-bar-row {
  display:grid;
  grid-template-columns:45px 1fr 30px;
  gap:12px;
  align-items:center;
  margin:12px 0;
}
.amr-bar-track {
  background:#edf3f2;
  border-radius:5px;
  overflow:hidden;
}
.amr-bar {
  height:22px;
  background:#548D88;
  border-radius:5px;
}
.amr-quality {
  display:flex;
  border-radius:7px;
  overflow:hidden;
  margin:15px 0;
}
.amr-quality span {
  background:#386D75;
  color:white;
  text-align:center;
  padding:8px 0;
}
.amr-quality span:last-child {
  background:#647174;
}
@media(max-width:850px) {
  .amr-overview-kpis {
    grid-template-columns:repeat(3,minmax(0,1fr));
  }
  .amr-overview-grid {
    grid-template-columns:1fr;
    gap:16px;
  }
}
@media(max-width:480px) {
  .amr-overview-kpis {
    grid-template-columns:repeat(2,minmax(0,1fr));
  }
}
</style>
"""

    result = replace_once(
        template, "</head>", css + "</head>"
    )

    result = replace_once(
        result,
        '<main>\n<div class="grid">',
        '<main>\n<div class="grid">\n' + overview
    )

    require(
        result.count('id="validated-overview"') == 1,
        "Overview insertion failed"
    )

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(result, encoding="utf-8")

    print("PASS: Dashboard generated")
    print("SHA-256:", hashlib.sha256(
        output.read_bytes()
    ).hexdigest())
    print("Output:", output)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--report", required=True, type=Path
    )

    parser.add_argument(
        "--output", required=True, type=Path
    )

    args = parser.parse_args()
    build(args.report, args.output)
