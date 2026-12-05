from simulator import random_genome, simulate_reads, reverse_complement
from indexing import build_oriented_reads, build_kmer_index
from overlap import find_candidates_with_offset, verify_candidates

def build_graph(overlaps):
    graph = {}
    for a, b, ov_len, err in overlaps:
        graph.setdefault(a, {})[b] = (ov_len * (1 - err), ov_len)
    return graph

def greedy_assemble(oriented, graph):
    n = len(oriented)
    indeg = [0] * n
    incoming = [[] for _ in range(n)]
    for a, nbrs in graph.items():
        for b, (weight, ov_len) in nbrs.items():
            indeg[b] += 1
            incoming[b].append((a, weight, ov_len))

    # Suppress reads fully contained in a longer read. For equal-length
    # duplicates retain the lower-index representative deterministically.
    contained = [False] * n
    for a, nbrs in graph.items():
        seq_a = oriented[a][2]
        for b, (_, ov_len) in nbrs.items():
            seq_b = oriented[b][2]
            if ov_len >= len(seq_b) and (
                len(seq_a) > len(seq_b)
                or (len(seq_a) == len(seq_b) and oriented[a][0] < oriented[b][0])
            ):
                contained[b] = True

    used = contained[:]
    for node, is_contained in enumerate(contained):
        if is_contained:
            used[node ^ 1] = True
    contigs = []
    for start in sorted(range(n), key=lambda x: indeg[x]):
        if used[start]:
            continue
        used[start] = used[start ^ 1] = True
        contig = oriented[start][2]
        cur = start
        while True:
            best, best_w, best_ov = None, -1, 0
            for b, (w, ov_len) in graph.get(cur, {}).items():
                if used[b] or len(oriented[b][2]) - ov_len < 1:
                    continue
                if w > best_w:
                    best, best_w, best_ov = b, w, ov_len
            if best is None:
                break
            contig += oriented[best][2][best_ov:]
            used[best] = used[best ^ 1] = True
            cur = best

        # Extend from the left using the best unused incoming overlap.
        cur = start
        prefix = ""
        while True:
            best, best_w, best_ov = None, -1, 0
            for a, weight, ov_len in incoming[cur]:
                if used[a] or len(oriented[a][2]) - ov_len < 1:
                    continue
                if weight > best_w:
                    best, best_w, best_ov = a, weight, ov_len
            if best is None:
                break
            prefix = oriented[best][2][:-best_ov] + prefix
            used[best] = used[best ^ 1] = True
            cur = best
        contig = prefix + contig
        contigs.append(contig)
    return contigs

if __name__ == "__main__":
    k = 12
    genome = random_genome(2000)
    reads = simulate_reads(genome, num_reads=300)

    oriented = build_oriented_reads(reads)
    index = build_kmer_index(oriented, k)
    candidates = find_candidates_with_offset(oriented, index, k)
    overlaps = verify_candidates(oriented, candidates)
    graph = build_graph(overlaps)

    contigs = sorted(greedy_assemble(oriented, graph), key=len, reverse=True)
    print("Numri i contig-eve:", len(contigs))
    print("Gjatesite e 5 me te medhenjve:", [len(c) for c in contigs[:5]])

    longest = contigs[0]
    probe = longest[len(longest) // 2: len(longest) // 2 + 50]
    in_genome = probe in genome or probe in reverse_complement(genome)
    print("Segmenti 50-bazesh i contig-ut gjendet ne genom (ose RC):", in_genome)
    print("Fillimi i contig-ut me te gjate:", longest[:60])
