
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent.parent

assemblies = {
    "562.99830": BASE / "data/raw/test_562.99830_contigs.fasta",
    "562.100577": BASE / "data/raw/test_562.100577_contigs.fasta",
}

reference_genes = {
    "gyrA": BASE / "data/reference/gyrA_reference.fasta",
    "parC": BASE / "data/reference/parC_reference.fasta",
}

aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5

for gene, ref_path in reference_genes.items():
    reference = str(next(SeqIO.parse(ref_path, "fasta")).seq).upper()

    print(f"\n{'=' * 50}\nGENE: {gene}")

    for genome_id, assembly_path in assemblies.items():
        best = None

        for contig in SeqIO.parse(assembly_path, "fasta"):
            sequence = str(contig.seq).upper()

            for strand, query in [
                ("+", sequence),
                ("-", str(Seq(sequence).reverse_complement())),
            ]:
                alignment = aligner.align(reference, query)[0]

                if best is None or alignment.score > best["score"]:
                    best = {
                        "score": alignment.score,
                        "contig": contig.id,
                        "strand": strand,
                        "alignment": alignment,
                    }

        indices = best["alignment"].indices
        ref_positions = indices[0]
        query_positions = indices[1]

        aligned = (ref_positions >= 0) & (query_positions >= 0)
        ref_aligned = ref_positions[aligned]
        query_aligned = query_positions[aligned]

        matches = sum(
            reference[r] == (
                str(Seq(next(
                    record.seq for record in SeqIO.parse(assembly_path, "fasta")
                    if record.id == best["contig"]
                )).reverse_complement()).upper()
                if best["strand"] == "-" else
                str(next(
                    record.seq for record in SeqIO.parse(assembly_path, "fasta")
                    if record.id == best["contig"]
                )).upper()
            )[q]
            for r, q in zip(ref_aligned, query_aligned)
        )

        coverage = len(set(ref_aligned)) / len(reference) * 100
        identity = matches / len(ref_aligned) * 100

        print(f"\nGenome: {genome_id}")
        print(f"Contig: {best['contig']}")
        print(f"Strand: {best['strand']}")
        print(f"Score: {best['score']}")
        print(f"Reference coverage: {coverage:.2f}%")
        print(f"Identity: {identity:.2f}%")
