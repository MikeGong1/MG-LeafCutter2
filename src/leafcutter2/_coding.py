"""Exact stop-codon checks and bounded access to the genomic reference."""

from functools import lru_cache
from leafcutter2._kernels import stop_distance

from Bio.Seq import Seq, reverse_complement
import pyfastx


def reference(fa):
    """Use small indexed slices in place of pyfastx.fetch's chromosome cache."""
    if not isinstance(fa, pyfastx.Fasta):
        return fa
    return _Windows(fa)


class _Windows:
    # Individual genes repeatedly visit the same short exons in both directions.
    def __init__(self, fa):
        self.fa = fa
        self.chrom = self.sequence = None

        self._size = 131072 if fa.is_gzip else 8192

    def fetch(self, chrom, interval):
        if self.chrom != chrom:
            seq = self.sequence = self.fa[chrom]
            self.chrom = chrom
            width = self._size

            # Refer to the sequence directly so discarding this reader frees
            # its current window without waiting for cyclic GC.
            @lru_cache(maxsize=(1 << 20) // width)
            def block(index):
                start = index * width
                return seq[start:start + width].seq

            self.block = block
        a, b = interval
        if a < 1 or b > len(self.sequence) or a > b:
            # A slice clips at the ends. Preserve the fetch API at the boundary.
            return self.fa.fetch(chrom, interval)
        start = a - 1
        i, offset = divmod(start, self._size)
        if b - start + offset <= self._size:
            return self.block(i)[offset:offset + b - start]
        last = (b - 1) // self._size
        return ''.join([self.block(i)[offset:],
                        *(self.block(j) for j in range(i + 1, last)),
                        self.block(last)[:b - last * self._size]])


def _distance(seq):
    distance = stop_distance(seq)
    if distance == -1:
        # Biopython defines ambiguity, gap, partial-codon and error semantics.
        protein = Seq(seq).translate()
        i = protein.find('*')
        return None if i < 0 else (len(protein) - i - 1) * 3
    return distance


def exon_reader(fa, chrom, strand):
    """Share only identical exon translations, with the entire carry in the key."""
    plus = strand == '+'
    fetch = fa.fetch

    @lru_cache(maxsize=4096)
    def exon(a, b, carry, final=False):
        seq = fetch(chrom, (a, b))
        n = (len(carry) + b - a + 1) % 3
        if plus:
            seq = carry + seq
            # In the original final pass [-0:] retains the whole sequence.
            left = seq[-n:] if final or n else ''
        else:
            seq += carry
            left = seq[:n]
            seq = reverse_complement(seq)
        coding = seq[:-n] if n else seq
        return left, _distance(coding), (len(coding) // 3) * 3

    return exon
