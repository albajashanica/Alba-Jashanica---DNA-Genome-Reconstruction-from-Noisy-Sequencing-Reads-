import random
from simulator import random_genome, simulate_reads, reverse_complement
from indexing import build_oriented_reads, build_kmer_index
from overlap import find_candidates_with_offset, verify_candidates
from assembler import build_graph, greedy_assemble
from consensus import build_pileup, build_consensus, edit_distance_banded

def mutation_counts_for_length(genome_length, n_sub=5, n_ins=3, n_del=3):
    """Scale the default synthetic mutation mix to fit the spacing constraints."""
    requested = {"SUB": n_sub, "INS": n_ins, "DEL": n_del}
    if genome_length <= 0 or min(requested.values()) < 0:
        raise ValueError("gjatesia duhet te jete pozitive dhe mutacionet jo negative")

    requested_total = sum(requested.values())
    if requested_total == 0 or genome_length < 120:
        return 0, 0, 0

    capacity = (genome_length - 120) // 60 + 1
    total = min(requested_total, capacity)
    exact = {kind: total * count / requested_total for kind, count in requested.items()}
    counts = {kind: int(value) for kind, value in exact.items()}
    remaining = total - sum(counts.values())
    priority = sorted(requested, key=lambda kind: exact[kind] - counts[kind], reverse=True)
    for kind in priority[:remaining]:
        counts[kind] += 1
    return counts["SUB"], counts["INS"], counts["DEL"]


def mutate_genome(genome, n_sub=5, n_ins=3, n_del=3, seed=7):
    if min(n_sub, n_ins, n_del) < 0:
        raise ValueError("numri i mutacioneve nuk mund te jete negativ")
    rng = random.Random(seed)
    total = n_sub + n_ins + n_del
    if total and len(genome) < 120:
        raise ValueError("genomi duhet te kete te pakten 120 baza per mutacionet e simuluara")
    lo, hi = 60, len(genome) - 60
    span = hi - lo
    capacity = span // 60 + 1 if total else 0
    if total > capacity:
        raise ValueError("ka shume mutacione per gjatesine e genomit dhe hapesiren minimale")
    slack = span - 60 * max(0, total - 1)
    offsets = sorted(rng.randint(0, slack) for _ in range(total)) if total else []
    positions = [lo + offset + i * 60 for i, offset in enumerate(offsets)]
    kinds = ["SUB"] * n_sub + ["INS"] * n_ins + ["DEL"] * n_del
    rng.shuffle(kinds)
    truth = []
    for p, kind in zip(positions, kinds):
        if kind == "SUB":
            alt = rng.choice([b for b in "ACGT" if b != genome[p]])
            truth.append(("SUB", p, genome[p], alt))
        elif kind == "INS":
            truth.append(("INS", p, "", rng.choice("ACGT")))
        else:
            truth.append(("DEL", p, genome[p], ""))
    sample = genome
    for kind, p, ref, alt in sorted(truth, key=lambda t: -t[1]):
        if kind == "SUB":
            sample = sample[:p] + alt + sample[p + 1:]
        elif kind == "INS":
            sample = sample[:p] + alt + sample[p:]
        else:
            sample = sample[:p] + sample[p + 1:]
    return sample, sorted(truth, key=lambda t: t[1])

def align_to_reference(cons, ref, band=60):
    """Rreshtim global me brez dhe gjurme kompakte ne bajte."""
    n, m = len(cons), len(ref)
    band = max(band, abs(n - m))
    inf = n + m + 1

    prev_lo = 0
    prev_hi = min(m, band)
    prev = list(range(prev_hi + 1))
    trace = [bytearray([2] * (prev_hi + 1))]

    for i in range(1, n + 1):
        lo = max(0, i - band)
        hi = min(m, i + band)
        cur = [inf] * (hi - lo + 1)
        back = bytearray(len(cur))
        for j in range(lo, hi + 1):
            up = prev[j - prev_lo] + 1 if prev_lo <= j <= prev_hi else inf
            diag = (prev[j - 1 - prev_lo] + (cons[i - 1] != ref[j - 1])
                    if j > 0 and prev_lo <= j - 1 <= prev_hi else inf)
            left = cur[j - 1 - lo] + 1 if j > lo else inf
            value = min(up, diag, left)
            cur[j - lo] = value
            if diag == value:
                back[j - lo] = 0
            elif up == value:
                back[j - lo] = 1
            else:
                back[j - lo] = 2
        prev, prev_lo, prev_hi = cur, lo, hi
        trace.append(back)

    if not prev_lo <= m <= prev_hi:
        return []
    i, j = n, m
    events = []
    while i > 0 or j > 0:
        lo = max(0, i - band)
        direction = trace[i][j - lo]
        if i > 0 and j > 0 and direction == 0:
            if cons[i - 1] != ref[j - 1]:
                events.append(("SUB", j - 1, ref[j - 1], cons[i - 1]))
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or direction == 1):
            events.append(("INS", j, "", cons[i - 1]))
            i -= 1
        else:
            events.append(("DEL", j - 1, ref[j - 1], ""))
            j -= 1
    events.reverse()
    return events

def merge_events(events):
    merged = []
    for kind, p, ref, alt in events:
        if merged:
            lk, lp, lref, lalt = merged[-1]
            if kind == "DEL" and lk == "DEL" and p == lp + len(lref):
                merged[-1] = (lk, lp, lref + ref, lalt)
                continue
            if kind == "INS" and lk == "INS" and p == lp:
                merged[-1] = (lk, lp, lref, lalt + alt)
                continue
        merged.append((kind, p, ref, alt))
    return merged


def evaluate(detected, truth, tol=3):
    matched = set()
    tp = 0
    for d in detected:
        for idx, t in enumerate(truth):
            if idx in matched:
                continue
            if (d[0] == t[0] and abs(d[1] - t[1]) <= tol
                    and d[2] == t[2] and d[3] == t[3]):
                matched.add(idx)
                tp += 1
                break
    return tp, len(detected) - tp, len(truth) - tp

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
    tp, fp, fn = evaluate(detected, truth)
    
    print("Mutacione te futura:", len(truth))
    for t in truth:
        print("  ", t)
    print("Variante te zbuluara:", len(detected))
    for d in detected:
        print("  ", d)
    print("Te sakta:", tp, "| Pozitive te rreme:", fp, "| Te humbura:", fn)
    print("Precizioni:", round(tp / max(1, len(detected)), 3))
    print("Ndjeshmeria:", round(tp / max(1, len(truth)), 3))
