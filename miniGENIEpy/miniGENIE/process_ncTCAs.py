import pysam
from collections import Counter

def extract_sequence_from_bam(bam_file, chrom, start, end, ref_fasta):

    bam = pysam.AlignmentFile(bam_file, "rb")
    ref = pysam.FastaFile(ref_fasta)

    result = []

    length_flanking = end - start 



    for pileupcol in bam.pileup(
        region=chrom,
        start=start - 1,
        end=end,
        truncate=True,
        stepper="all"
    ):
        pos = pileupcol.pos + 1
        if pos < start or pos > end:
            continue

        ref_base = ref.fetch(chrom, pileupcol.pos, pileupcol.pos + 1).upper()

        bases = []
        for pr in pileupcol.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            base = pr.alignment.query_sequence[pr.query_position].upper()
            bases.append(base)

        counts = Counter(bases)
        base_counts = {b if b not in [".", ","] else ref_base: 0 for b in counts}
        for b, c in counts.items():
            base_key = ref_base if b in [".", ","] else b
            base_counts[base_key] += c

        counts_str = "/".join(f"{base}:{count}" for base, count in sorted(base_counts.items()))
        result.append(counts_str)

    return result

