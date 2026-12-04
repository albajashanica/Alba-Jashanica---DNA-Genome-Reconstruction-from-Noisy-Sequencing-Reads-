from simulator import random_genome, simulate_reads, reverse_complement
from indexing import build_oriented_reads, build_kmer_index
from overlap import find_candidates_with_offset, verify_candidates
from assembler import build_graph, greedy_assemble
from consensus import build_pileup, build_consensus, edit_distance_banded
from mutations import mutate_genome, align_to_reference, merge_events, evaluate

def variant_support(variant, reference, reads, flank=12, index=None, oriented=None, k=12):
    kind, p, ref_allele, alt_allele = variant
    end = p + len(ref_allele)
    ref_win = reference[p - flank:end + flank]
    alt_win = reference[p - flank:p] + alt_allele + reference[end:end + flank]

    if index is None or oriented is None:
        ref_support = alt_support = 0
        for read in reads:
            both = (read, reverse_complement(read))
            if any(ref_win in seq for seq in both):
                ref_support += 1
            if any(alt_win in seq for seq in both):
                alt_support += 1
        return alt_support, ref_support

    # Perdore indeksin k-mer per te pare reads qe kane nje ankorim anesor.
    candidates = set()
    for anchor in (ref_win[:k], ref_win[-k:]):
        if len(anchor) != k:
            continue
        hits = index.get(anchor, ())
        if hits:
            candidates.update(node_id // 2 for node_id, _ in hits)
            break

    if not candidates:
        # Ankorimet e perseritura mund te mungojne ne indeks; kontrollo te gjitha reads.
        candidates = range(len(reads))

    ref_support = alt_support = 0
    for read_id in candidates:
        forward = oriented[read_id * 2][2] if oriented is not None else reads[read_id]
        reverse = oriented[read_id * 2 + 1][2] if oriented is not None else reverse_complement(reads[read_id])
        if ref_win in forward or ref_win in reverse:
            ref_support += 1
        if alt_win in forward or alt_win in reverse:
            alt_support += 1
    return alt_support, ref_support


def filter_variants(variants, reference, reads, min_alt=3, index=None, oriented=None, k=12):
    rows = []
    for variant in variants:
        alt_s, ref_s = variant_support(
            variant, reference, reads, index=index, oriented=oriented, k=k)
        passed = alt_s >= min_alt and alt_s > ref_s
        rows.append((variant, alt_s, ref_s, passed))
    return rows

if __name__ == "__main__":
    k = 12
    reference = random_genome(2000)
    sample, truth = mutate_genome(reference)
    reads = simulate_reads(sample, num_reads=300)

    oriented = build_oriented_reads(reads)
    index = build_kmer_index(oriented, k)
    candidates = find_candidates_with_offset(oriented, index, k)
    overlaps = verify_candidates(oriented, candidates)
    graph = build_graph(overlaps)
    contigs = sorted(greedy_assemble(oriented, graph), key=len, reverse=True)

    counts, ins, used = build_pileup(contigs[0], reads, k)
    corrected = build_consensus(contigs[0], counts, ins)
    rc = reverse_complement(corrected)
    if edit_distance_banded(rc, reference) < edit_distance_banded(corrected, reference):
        corrected = rc

    events = merge_events(align_to_reference(corrected, reference))
    edge = 15
    detected = [e for e in events if edge <= e[1] <= len(reference) - edge]

    rows = filter_variants(detected, reference, reads)
    print("Varianti | reads qe mbeshtesin variantin | reads qe mbeshtesin referencen | rezultati")
    for v, a, r, ok in rows:
        print(v, "|", a, "|", r, "|", "KALON" if ok else "FILTROHET")

    final = [v for v, a, r, ok in rows if ok]
    tp, fp, fn = evaluate(final, truth)
    print("Para filtrimit: variante =", len(detected))
    print("Pas filtrimit: variante =", len(final))
    print("Te sakta:", tp, "| Pozitive te rreme:", fp, "| Te humbura:", fn)
    print("Precizioni:", round(tp / max(1, len(final)), 3))
    print("Ndjeshmeria:", round(tp / max(1, len(truth)), 3))
