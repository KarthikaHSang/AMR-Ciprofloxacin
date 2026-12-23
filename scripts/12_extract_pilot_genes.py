
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import PairwiseAligner

BASE = Path(__file__).resolve().parents[1]

GENES = {
    "gyrA": {
        "reference": "data/reference/gyrA_reference.fasta",
        "resistant": ("562.99830", "accn|562.99830.con.0007", "+"),
        "susceptible": ("562.100577", "accn|562.100577.con.0008", "-")
    },
    "parC": {
        "reference": "data/reference/parC_reference.fasta",
        "resistant": ("562.99830", "accn|562.99830.con.0002", "-"),
        "susceptible": ("562.100577", "accn|562.100577.con.0004", "-")
    }
}

ASSEMBLIES = {
    "562.99830": BASE / "data/raw/test_562.99830_contigs.fasta",
    "562.100577": BASE / "data/raw/test_562.100577_contigs.fasta"
}

OUT = BASE / "results/sequences"
OUT.mkdir(parents=True, exist_ok=True)

aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5

for gene, info in GENES.items():

    reference = str(
        SeqIO.read(BASE / info["reference"], "fasta").seq
    ).upper()

    print(f"\nProcessing {gene}")

    for phenotype in ("resistant", "susceptible"):

        genome_id, contig_id, strand = info[phenotype]

        records = SeqIO.to_dict(
            SeqIO.parse(ASSEMBLIES[genome_id], "fasta")
        )

        if contig_id not in records:
            raise ValueError(f"Missing contig: {contig_id}")

        sequence = str(records[contig_id].seq).upper()

        if strand == "-":
            sequence = str(Seq(sequence).reverse_complement())

        alignments = aligner.align(reference, sequence)

        if len(alignments) == 0:
            raise ValueError(
                f"No alignment found for {gene}, {genome_id}"
            )

        alignment = alignments[0]

        ref_blocks = alignment.aligned[0]
        target_blocks = alignment.aligned[1]

        ref_covered = sum(end - start for start, end in ref_blocks)
        coverage = 100 * ref_covered / len(reference)

        target_start = min(start for start, end in target_blocks)
        target_end = max(end for start, end in target_blocks)

        extracted = sequence[target_start:target_end]

        if coverage < 99:
            raise ValueError(
                f"Incomplete {gene} alignment: {coverage:.2f}%"
            )

        output = OUT / f"{gene}_{phenotype}.fasta"

        record = SeqRecord(
            Seq(extracted),
            id=f"{gene}_{phenotype}",
            description=f"Genome {genome_id}; strand {strand}"
        )

        SeqIO.write(record, output, "fasta")

        print(f"  Sample: {phenotype}")
        print(f"  Genome: {genome_id}")
        print(f"  Strand: {strand}")
        print(f"  Alignment score: {alignment.score}")
        print(f"  Reference coverage: {coverage:.2f}%")
        print(f"  Extracted length: {len(extracted)} bp")
        print(f"  Saved: {output.name}")

print("\nExtraction complete.")
