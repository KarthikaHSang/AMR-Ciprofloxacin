
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from pathlib import Path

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

    print(f"\n{'=' * 55}")
    print(f"REFERENCE GENE: {gene}")
    print(f"Reference length: {len(reference)} bp")

    for genome_id, assembly_path in assemblies.items():
        contigs = list(SeqIO.parse(assembly_path, "fasta"))
        candidates = []

        for contig in contigs:
            sequence = str(contig.seq).upper()

            for strand, query in [
                ("+", sequence),
                ("-", str(Seq(sequence).reverse_complement())),
            ]:
                alignment = aligner.align(reference, query)[0]
                candidates.append({
                    "score": alignment.score,
                    "contig": contig.id,
                    "strand": strand,
                    "alignment": alignment,
                })

        best = max(candidates, key=lambda x: x["score"])

        print(f"\nGenome: {genome_id}")
        print(f"Best contig: {best['contig']}")
        print(f"Strand: {best['strand']}")
        print(f"Alignment score: {best['score']}")
        print(best["alignment"])
