"""Demonstron kufizimin e montimit greedy ne rajone te perseritura."""
import argparse

from assembler import build_graph, greedy_assemble
from indexing import build_kmer_index, build_oriented_reads
from overlap import find_candidates_with_offset, verify_candidates
from simulator import genome_with_repeats, simulate_reads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome-len", type=int, default=9000)
    parser.add_argument("--reads", type=int, default=2700)
    parser.add_argument("--read-len", type=int, default=100)
    args = parser.parse_args()
    genome = genome_with_repeats(args.genome_len)
    reads = simulate_reads(genome, args.reads, args.read_len, error_rate=0.01)
    oriented = build_oriented_reads(reads)
    index = build_kmer_index(oriented, 12)
    candidates = find_candidates_with_offset(oriented, index, 12)
    overlaps = verify_candidates(oriented, candidates, k=12)
    contigs = sorted(greedy_assemble(oriented, build_graph(overlaps)), key=len, reverse=True)
    print(f"Reads: {len(reads)}")
    print(f"Contig-e: {len(contigs)}")
    print(f"Contig-u më i gjatë: {len(contigs[0]) if contigs else 0}")
    print(f"Gjatësia e genomit: {len(genome)}")


if __name__ == "__main__":
    main()
