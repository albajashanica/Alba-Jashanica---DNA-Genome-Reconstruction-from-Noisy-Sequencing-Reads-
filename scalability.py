import sys
import csv
import math
import time
import argparse
import os
import ctypes
import random

from simulator import random_genome, simulate_reads, reverse_complement
from indexing import build_oriented_reads, build_kmer_index
from overlap import find_candidates_with_offset, verify_candidates
from assembler import build_graph, greedy_assemble
from consensus import build_pileup, build_consensus, edit_distance_banded
from mutations import mutate_genome, align_to_reference, merge_events, evaluate
from filtering import filter_variants


def process_peak_memory_mb():
    """Kthen memorien kulmore te procesit pa gjurmuar cdo alokim."""
    if os.name == "nt":
        from ctypes import wintypes
        class Counters(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t),
                ("PrivateUsage", ctypes.c_size_t),
            ]
        counters = Counters()
        counters.cb = ctypes.sizeof(counters)
        get_process = ctypes.WinDLL("kernel32").GetCurrentProcess
        get_process.restype = wintypes.HANDLE
        query = ctypes.WinDLL("psapi").GetProcessMemoryInfo
        query.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        query.restype = wintypes.BOOL
        if query(get_process(), ctypes.byref(counters), counters.cb):
            return counters.PeakWorkingSetSize / 1024 / 1024
        return 0.0
    try:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return peak / (1024 if peak < 10**10 else 1024**2)
    except ImportError:
        return 0.0


def run_size(num_reads, coverage=30, read_len=100, k=12, error_rate=0.01,
             do_consensus=True, var_limit=1200, min_overlap=30,
             max_overlap_error=0.08):
    if num_reads <= 0:
        raise ValueError("num_reads duhet te jete pozitiv")
    if coverage <= 0:
        raise ValueError("coverage duhet te jete pozitiv")
    if read_len <= 0:
        raise ValueError("read_len duhet te jete pozitiv")
    if k <= 0:
        raise ValueError("k duhet te jete pozitiv")
    if k > read_len:
        raise ValueError("k nuk mund te jete me i madh se read_len")
    if not 0 <= error_rate <= 1:
        raise ValueError("error_rate duhet te jete nga 0 deri ne 1")
    if min_overlap <= 0:
        raise ValueError("min_overlap duhet te jete pozitiv")
    if not 0 <= max_overlap_error <= 1:
        raise ValueError("max_overlap_error duhet te jete nga 0 deri ne 1")
    if var_limit < 0:
        raise ValueError("var_limit nuk mund te jete negativ")
    genome_len = max(read_len, num_reads * read_len // coverage)
    rng = random.Random(42)
    reference = random_genome(genome_len, rng=rng)


    total_mut = genome_len // 300
    if total_mut >= 3:
        n_ins = max(1, total_mut // 4)
        n_del = max(1, total_mut // 4)
        n_sub = max(1, total_mut - n_ins - n_del)
        sample, truth = mutate_genome(reference, n_sub, n_ins, n_del)
    else:
        sample, truth = reference, []

    reads = simulate_reads(sample, num_reads, read_len, error_rate, rng=rng)

    t0 = time.perf_counter()

    oriented = build_oriented_reads(reads)
    index = build_kmer_index(oriented, k)
    t1 = time.perf_counter()

    candidates = find_candidates_with_offset(oriented, index, k)
    t2 = time.perf_counter()

    overlaps = verify_candidates(
        oriented, candidates, min_overlap=min_overlap,
        max_error=max_overlap_error, k=k)
    t3 = time.perf_counter()

    graph = build_graph(overlaps)
    contigs = greedy_assemble(oriented, graph)
    if not contigs:
        raise ValueError("Nuk u montua asnje contig; kontrollo madhesine dhe parametrat")
    t4 = time.perf_counter()

    used, corrected = None, None
    if do_consensus:
        draft = max(contigs, key=len)
        counts, ins, used = build_pileup(draft, reads, k)
        corrected = build_consensus(draft, counts, ins)
    t5 = time.perf_counter()

    tp = fp = fn = accuracy = ed_sample = None
    n_variants = None
    t_var = None
    mem_var = None
    if do_consensus and num_reads <= var_limit:
        tv0 = time.perf_counter()
        rc = reverse_complement(corrected)
        if edit_distance_banded(rc, reference) < edit_distance_banded(corrected, reference):
            corrected = rc
        events = merge_events(align_to_reference(corrected, reference))
        edge = 15
        detected = [e for e in events if edge <= e[1] <= len(reference) - edge]
        rows = filter_variants(detected, reference, reads)
        final = [r[0] for r in rows if r[3]]
        tp, fp, fn = evaluate(final, truth)
        n_variants = len(final)
        ed_sample = edit_distance_banded(corrected, sample)
        accuracy = round(1 - ed_sample / len(sample), 4)
        t_var = round(time.perf_counter() - tv0, 2)
    # Read after optional variant evaluation. Use one memory metric at every
    # dataset size; run each size in its own process for comparable peaks.
    peak = process_peak_memory_mb()
    n = len(oriented)
    longest = max(len(c) for c in contigs)
    sorted_lengths = sorted((len(c) for c in contigs), reverse=True)
    half = sum(sorted_lengths) / 2
    cumulative = 0
    n50 = 0
    for length in sorted_lengths:
        cumulative += length
        if cumulative >= half:
            n50 = length
            break
    t_total = t5 - t0
    return {
        "reads": num_reads,
        "genome_len": genome_len,
        "naive": n * (n - 1),
        "candidates": len(candidates),
        "overlaps": len(overlaps),
        "contigs": len(contigs),
        "n50": n50,
        "longest_pct": round(100 * longest / genome_len, 1),
        "total_contig_bases_pct": round(100 * sum(map(len, contigs)) / genome_len, 1),
        "reads_used_pct": round(100 * used / num_reads, 1) if used is not None else None,
        "t_index": round(t1 - t0, 2),
        "t_cand": round(t2 - t1, 2),
        "t_verify": round(t3 - t2, 2),
        "t_graph": round(t4 - t3, 2),
        "t_consensus": round(t5 - t4, 2),
        "t_total": round(t_total, 2),
        "ms_per_read": round(1000 * t_total / num_reads, 1),
        "memory_mb": round(peak, 1),
        "memory_method": "process_peak",
        "min_overlap": min_overlap,
        "max_overlap_error": max_overlap_error,
        "mutations_true": len(truth),
        "variants_found": n_variants,
        "variants_correct": tp,
        "false_alarms": fp,
        "missed": fn,
        "variant_precision": (round(tp / (tp + fp), 4)
                              if tp is not None and tp + fp > 0 else None),
        "variant_sensitivity": (round(tp / (tp + fn), 4)
                                if tp is not None and tp + fn > 0 else None),
        "accuracy": accuracy,
        "t_variants": t_var,
        "mem_variants_mb": mem_var,
        "consensus": do_consensus,
    }


def fit_power(xs, ys):
    """Pershtat y = a * x^b ne shkalle log-log. Kthen (a, b)."""
    pts = [(math.log(x), math.log(y)) for x, y in zip(xs, ys) if x > 0 and y and y > 0]
    if len(pts) < 2:
        return None
    mx = sum(p[0] for p in pts) / len(pts)
    my = sum(p[1] for p in pts) / len(pts)
    den = sum((p[0] - mx) ** 2 for p in pts)
    if den == 0:
        return None
    b = sum((p[0] - mx) * (p[1] - my) for p in pts) / den
    a = math.exp(my - b * mx)
    return a, b


def analyze_scaling(results):
    reads = [r["reads"] for r in results]
    print("\n=== Analiza e shkallezimit (pershtatje y ~ n^alpha) ===")
    series = [
        ("Krahasime naive teorike", "naive"),
        ("Kandidate me indeks", "candidates"),
        ("Koha (s)", "t_total"),
        ("Memoria (MB)", "memory_mb"),
    ]
    fits = {}
    for label, key in series:
        fit = fit_power(reads, [r[key] for r in results])
        if fit:
            fits[key] = fit
            print(f"{label:<22} alpha = {fit[1]:.2f}")
    print("Alpha permbledh pikat e matura; nuk garanton te njejtin shkallezim ne dataset-e te tjera.")
    print("Nuk bëhet ekstrapolim kohe ose memorieje nga këto prova sintetike.")


def main():
    ap = argparse.ArgumentParser(description="Vlereson shkallezueshmerine e rindertimit te genomit")
    ap.add_argument("sizes", nargs="*", type=int,
                    help="numri i reads per secilin test (parazgjedhja: 300 ... 19200)")
    ap.add_argument("--coverage", type=int, default=30)
    ap.add_argument("--read-len", type=int, default=100)
    ap.add_argument("--k", type=int, default=12)
    ap.add_argument("--error-rate", type=float, default=0.01)
    ap.add_argument("--min-overlap", type=int, default=30)
    ap.add_argument("--max-overlap-error", type=float, default=0.08)
    ap.add_argument("--var-limit", type=int, default=1200,
                    help="zbulimi i varianteve kryhet vetem deri ne kete numer reads")
    ap.add_argument("--no-consensus", action="store_true",
                    help="kapercen consensus-in dhe zbulimin e varianteve")
    ap.add_argument("--out", default="scalability_results.csv")
    ap.add_argument("--append", action="store_true",
                    help="shton madhesi te reja ne CSV ekzistuese")
    args = ap.parse_args()

    sizes = args.sizes or [300, 600, 1200, 2400, 4800, 9600, 19200]
    results = []
    print("reads   genomi   naive        kandidate overlap-e contigs N50   me_i_gjati% baza% perdorur%  "
          "koha(s)   ms/read  mem(MB)", flush=True)

    append_existing = args.append and os.path.exists(args.out) and os.path.getsize(args.out) > 0
    with open(args.out, "a" if append_existing else "w", newline="") as f:
        w = None
        for size in sizes:
            r = run_size(size, args.coverage, args.read_len, args.k, args.error_rate,
                         do_consensus=not args.no_consensus, var_limit=args.var_limit,
                         min_overlap=args.min_overlap,
                         max_overlap_error=args.max_overlap_error)
            results.append(r)
            if w is None:
                fields = list(r.keys())
                if append_existing:
                    with open(args.out, newline="") as existing_file:
                        existing_fields = next(csv.reader(existing_file), [])
                    if existing_fields != fields:
                        raise ValueError("Header-i i CSV ekzistues nuk perputhet me rezultatet e reja")
                w = csv.DictWriter(f, fieldnames=fields)
                if not append_existing:
                    w.writeheader()
            w.writerow(r)
            f.flush()

            used = r["reads_used_pct"] if r["reads_used_pct"] is not None else "-"
            print(f"{r['reads']:<7} {r['genome_len']:<8} {r['naive']:<12} {r['candidates']:<10} "
                  f"{r['overlaps']:<9} {r['contigs']:<6} {r['n50']:<5} {r['longest_pct']:<11} "
                  f"{r['total_contig_bases_pct']:<8} {used:<10} "
                  f"{r['t_total']:<9} {r['ms_per_read']:<8} {r['memory_mb']}", flush=True)
            if r["variants_found"] is not None:
                print(f"        variante: {r['variants_correct']}/{r['mutations_true']} te sakta, "
                      f"{r['false_alarms']} pozitive te rreme, {r['missed']} te humbura, "
                      f"precision={r['variant_precision']}, "
                      f"sensitivitet={r['variant_sensitivity']}, "
                      f"saktesia={r['accuracy']}, koha e varianteve={r['t_variants']}s", flush=True)

    print("U ruajt:", args.out)

    if len(results) >= 6:
        analyze_scaling(results)


if __name__ == "__main__":
    main()
