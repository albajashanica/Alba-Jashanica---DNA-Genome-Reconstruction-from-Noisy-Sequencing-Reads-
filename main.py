import argparse
import random
import time
import tracemalloc

from simulator import random_genome, simulate_reads, reverse_complement
from indexing import build_oriented_reads, build_kmer_index
from overlap import find_candidates_with_offset, verify_candidates
from assembler import build_graph, greedy_assemble
from consensus import build_pileup, build_consensus, edit_distance_banded
from mutations import (
    mutate_genome, mutation_counts_for_length, align_to_reference, merge_events, evaluate,
)
from filtering import filter_variants


def process_peak_memory_mb():
    """Kthen memorien kulmore te procesit pa gjurmuar cdo alokim."""
    if __import__("os").name == "nt":
        import ctypes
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
        return None
    try:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return peak / (1024 if peak < 10**10 else 1024**2)
    except (ImportError, AttributeError):
        return None


def read_sequences(path, return_qualities=False):
    """Lexon sekuenca ADN-je nga FASTA ose FASTQ (te thjeshte ose .gz)."""
    import gzip
    opener = gzip.open if path.lower().endswith(".gz") else open
    seqs, qualities = [], []
    with opener(path, "rt", encoding="ascii") as fh:
        first = next((line.strip() for line in fh if line.strip()), "")
        if not first:
            raise ValueError(f"Nuk u gjeten sekuenca ne {path}")
        if first.startswith(">"):
            chunks = []
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if chunks:
                        seqs.append("".join(chunks).upper())
                        qualities.append(None)
                        chunks = []
                else:
                    chunks.append(line)
            if chunks:
                seqs.append("".join(chunks).upper())
                qualities.append(None)
        elif first.startswith("@"):
            header = first
            record = 1
            while header:
                sequence = fh.readline().strip()
                plus = fh.readline().strip()
                quality = fh.readline().rstrip("\r\n")
                if not sequence or not plus.startswith("+") or len(sequence) != len(quality):
                    raise ValueError(f"Regjistrim FASTQ i pavlefshem: {record}")
                seqs.append(sequence.upper())
                qualities.append(quality)
                header = next((line.strip() for line in fh if line.strip()), "")
                if header and not header.startswith("@"):
                    raise ValueError(f"Titull FASTQ i pavlefshem para regjistrimit {record + 1}")
                record += 1
        else:
            raise ValueError("Inputi duhet te jete FASTA ose FASTQ (mundesisht .gz)")
    valid = set("ACGT")
    kept = [(s, q) for s, q in zip(seqs, qualities) if s and set(s) <= valid]
    seqs = [s for s, _ in kept]
    qualities = [q for _, q in kept]
    if not seqs:
        raise ValueError("Nuk u gjeten reads te vlefshme te ADN-se (A/C/G/T)")
    return (seqs, qualities) if return_qualities else seqs



def orient_to_reference(sequence, reference, k=21, step=100):
    """Zgjedh orientimin nga ankorat k-mer pa rreshtuar me gjithe reference."""
    if len(sequence) < k or len(reference) < k:
        reverse = reverse_complement(sequence)
        forward_hit = reference.find(sequence)
        reverse_hit = reference.find(reverse)
        return reverse if reverse_hit >= 0 and (forward_hit < 0 or reverse_hit < forward_hit) else sequence

    reverse = reverse_complement(sequence)
    positions = list(range(0, len(sequence) - k + 1, step))
    last = len(sequence) - k
    if not positions or positions[-1] != last:
        positions.append(last)

    forward_hits = sum(reference.find(sequence[pos:pos + k]) >= 0 for pos in positions)
    reverse_hits = sum(reference.find(reverse[pos:pos + k]) >= 0 for pos in positions)
    # Ne barazim mbahet orientimi fillestar; rreshtimi global me genom te plote
    # mund te kthehet ne O(n*m) kur contig-u eshte shume me i shkurter.
    return reverse if reverse_hits > forward_hits else sequence


def locate_on_reference(sequence, reference, k=21, step=200):
    """Gjen dritaren e referencës ku rreshtohet contig-u, nga ankorat k-mer."""
    if len(sequence) < k:
        return None
    diagonals = []
    positions = list(range(0, len(sequence) - k + 1, step))
    last = len(sequence) - k
    if not positions or positions[-1] != last:
        positions.append(last)
    for pos in positions:
        mer = sequence[pos:pos + k]
        hit = reference.find(mer)
        # Merr disa kopje te nje ankore, por kufizon perseritjet shume te medha.
        copies = 0
        while hit >= 0 and copies < 20:
            diagonals.append(hit - pos)
            copies += 1
            hit = reference.find(mer, hit + 1)
    if not diagonals:
        return None
    median = sorted(diagonals)[len(diagonals) // 2]
    kept = [d for d in diagonals if abs(d - median) <= 500]
    if not kept:
        return None
    return max(0, min(kept)), min(len(reference), max(kept) + len(sequence))


def run_pipeline(genome_len=333333, num_reads=100000, read_len=100, error_rate=0.01,
                 k=12, min_overlap=30, max_overlap_error=0.08,
                 reads_path=None, reference_path=None, max_neighbors=20,
                 len_jitter=0, dup_prob=0.0, hot_fraction=0.0):
    if genome_len <= 0:
        raise ValueError("genome_len duhet te jete pozitiv")
    if num_reads <= 0:
        raise ValueError("num_reads duhet te jete pozitiv")
    if read_len <= 0:
        raise ValueError("read_len duhet te jete pozitiv")
    if not 0 <= error_rate <= 1:
        raise ValueError("error_rate duhet te jete nga 0 deri ne 1")
    if k <= 0:
        raise ValueError("k duhet te jete pozitiv")
    if min_overlap <= 0:
        raise ValueError("min_overlap duhet te jete pozitiv")
    if reads_path is None and read_len > genome_len:
        raise ValueError("read_len nuk mund te jete me i madh se genome_len")
    if reference_path and not reads_path:
        raise ValueError("--reference perdoret se bashku me --reads-file")
    if not 0 <= max_overlap_error <= 1:
        raise ValueError("max_overlap_error duhet te jete nga 0 deri ne 1")
    if max_neighbors is not None and max_neighbors < 0:
        raise ValueError("max_neighbors duhet te jete zero, pozitiv ose None")
    trace_memory = num_reads <= 5000 and reads_path is None
    if trace_memory:
        tracemalloc.start()
    t0 = time.perf_counter()
    timings = {}
    simulated = reads_path is None
    truth = []
    sample = None
    if simulated:
        rng = random.Random(42)
        reference = random_genome(genome_len, rng=rng)
        mutation_counts = mutation_counts_for_length(genome_len)
        sample, truth = mutate_genome(reference, *mutation_counts)
        reads = simulate_reads(sample, num_reads, read_len, error_rate, rng=rng,
                               len_jitter=len_jitter, dup_prob=dup_prob,
                               hot_fraction=hot_fraction)
        qualities = None
    else:
        reads, qualities = read_sequences(reads_path, return_qualities=True)
        reference = read_sequences(reference_path)[0] if reference_path else None
    if k > max(map(len, reads)):
        raise ValueError("k nuk mund te jete me i madh se read-i me i gjate")

    input_elapsed = time.perf_counter() - t0
    pipeline_t0 = time.perf_counter()

    print(f"[1/6] Po indeksohen {len(reads):,} reads...", flush=True)
    oriented = build_oriented_reads(reads)
    index = build_kmer_index(oriented, k)
    phase = time.perf_counter(); timings["indexing_s"] = phase - pipeline_t0
    print("[2/6] Po gjenerohen kandidatet...", flush=True)
    candidates = find_candidates_with_offset(
        oriented, index, k, max_neighbors=None if max_neighbors == 0 else max_neighbors)
    phase2 = time.perf_counter(); timings["candidates_s"] = phase2 - phase
    print(f"[3/6] Po verifikohen {len(candidates):,} kandidatet...", flush=True)
    overlaps = verify_candidates(oriented, candidates, min_overlap, max_overlap_error, k=k)
    phase3 = time.perf_counter(); timings["verification_s"] = phase3 - phase2
    print(f"[4/6] Po montohen {len(overlaps):,} overlap-et...", flush=True)
    graph = build_graph(overlaps)
    contigs = sorted(greedy_assemble(oriented, graph), key=len, reverse=True)
    phase4 = time.perf_counter(); timings["assembly_s"] = phase4 - phase3
    if not contigs:
        raise ValueError("Nuk u montua asnje contig; kontrollo gjatesine e reads dhe parametrat")
    draft = contigs[0]
    print("[5/6] Po ndertohet consensus-i...", flush=True)
    counts, ins, used = build_pileup(draft, reads, k, qualities)
    corrected = build_consensus(draft, counts, ins)
    phase5 = time.perf_counter(); timings["consensus_s"] = phase5 - phase4

    output_contigs = [corrected] + contigs[1:]
    final_rows = []
    ed_sample = ed_ref = accuracy = accuracy_ref = None
    tp = fp = fn = None
    coverage_pct = None
    if reference is not None:
        print("[6/6] Po krahasohet me referencen dhe po raportohen variantet...", flush=True)
        coverage_intervals = []
        detected_events = set()
        primary_events = None
        primary_window = None
        primary_span = None
        pad = 30

        for contig_index, sequence in enumerate(output_contigs):
            sequence = orient_to_reference(sequence, reference)
            output_contigs[contig_index] = sequence
            if contig_index == 0:
                corrected = sequence
            span = locate_on_reference(sequence, reference)
            if span is None:
                if contig_index == 0:
                    raise ValueError("Contig-u kryesor nuk u gjet mbi referencë me ankora k-mer")
                continue

            lo, hi = span
            coverage_intervals.append(span)
            wlo, whi = max(0, lo - pad), min(len(reference), hi + pad)
            window = reference[wlo:whi]
            local_events = merge_events(align_to_reference(sequence, window))
            events = [(kind, pos + wlo, ref, alt) for kind, pos, ref, alt in local_events]
            margin = pad + 15
            detected_events.update(
                event for event in events
                if wlo + margin <= event[1] < whi - margin
            )
            if contig_index == 0:
                primary_events = events
                primary_window = window
                primary_span = span

        if primary_events is None or primary_window is None or primary_span is None:
            raise ValueError("Contig-u nuk u gjet mbi referencë me ankorat k-mer")

        detected = sorted(detected_events, key=lambda event: (event[1], event[0], event[2], event[3]))
        rows = filter_variants(
            detected, reference, reads, index=index, oriented=oriented, k=k)
        final_rows = [r for r in rows if r[3]]
        ed_ref = sum(
            len(alt) if kind == "INS" else len(ref) if kind == "DEL" else 1
            for kind, _, ref, alt in primary_events
        )
        accuracy_ref = round(1 - ed_ref / max(1, len(primary_window)), 4)
        merged_intervals = []
        for start, end in sorted(coverage_intervals):
            if merged_intervals and start <= merged_intervals[-1][1]:
                merged_intervals[-1] = (
                    merged_intervals[-1][0], max(merged_intervals[-1][1], end))
            else:
                merged_intervals.append((start, end))
        covered_bases = sum(end - start for start, end in merged_intervals)
        coverage_pct = round(100 * covered_bases / max(1, len(reference)), 1)
        if simulated:
            sample_span = locate_on_reference(corrected, sample)
            if sample_span is not None:
                sample_lo, sample_hi = sample_span
                sample_window = sample[max(0, sample_lo - pad):min(len(sample), sample_hi + pad)]
                ed_sample = edit_distance_banded(corrected, sample_window)
                accuracy = round(1 - ed_sample / max(1, len(sample_window)), 4)
            tp, fp, fn = evaluate([r[0] for r in final_rows], truth)
        timings["reference_s"] = time.perf_counter() - phase5
    else:
        timings["reference_s"] = 0.0

    elapsed = time.perf_counter() - t0
    peak = (tracemalloc.get_traced_memory()[1] / 1024 / 1024
            if trace_memory else process_peak_memory_mb())
    if trace_memory:
        tracemalloc.stop()
    n = len(oriented)
    stats = {
        "reads_total": len(reads), "reads_used": used,
        "pct_reads_used": round(100 * used / max(1, len(reads)), 1),
        "nodes": n, "naive_comparisons": n * (n - 1),
        "candidate_comparisons": len(candidates), "overlaps": len(overlaps),
        "avg_overlap_len": round(sum(o[2] for o in overlaps) / max(1, len(overlaps)), 1),
        "avg_overlap_quality": round(sum(1 - o[3] for o in overlaps) / max(1, len(overlaps)), 3),
        "contigs": len(contigs), "reconstruction_length": len(corrected),
        "assembled_bases": sum(map(len, contigs)) - len(draft) + len(corrected),
        "true_length": len(sample) if sample is not None else (len(reference) if reference else None),
        "coverage_pct": coverage_pct, "timings": {k: round(v, 2) for k, v in timings.items()},
        "edit_distance_sample": ed_sample, "accuracy": accuracy,
        "edit_distance_reference": ed_ref, "accuracy_reference": accuracy_ref,
        "mutations_inserted": len(truth) if simulated else None,
        "mutations_correct": tp, "false_alarms": fp, "missed": fn,
        "input_time_s": round(input_elapsed, 2),
        "time_s": round(elapsed, 2), "pipeline_time_s": round(elapsed - input_elapsed, 2),
        "peak_memory_mb": round(peak, 2) if peak is not None else None,
        "memory_method": ("tracemalloc (alokimet Python)" if trace_memory
                          else "memoria kulmore e procesit"),
        "variants_reported": len(final_rows),
        "reference_available": reference is not None,
    }
    return corrected, final_rows, stats, output_contigs


def save_outputs(corrected, final_rows, contigs=None):
    contigs = contigs or [corrected]
    with open("reconstructed.fasta", "w", encoding="ascii") as f:
        for ci, sequence in enumerate(contigs, 1):
            f.write(f">contig_{ci} length={len(sequence)}\n")
            for i in range(0, len(sequence), 70):
                f.write(sequence[i:i + 70] + "\n")
    with open("variants_report.txt", "w", encoding="utf-8") as f:
        f.write("lloji\tpozicioni_0_based\tbaza_ref\tbaza_alternative\treads_variant\treads_ref\n")
        for (kind, pos, ref, alt), a, r, _ in final_rows:
            f.write(f"{kind}\t{pos}\t{ref or '-'}\t{alt or '-'}\t{a}\t{r}\n")


def print_report(s):
    print("====== RAPORTI I RINDERTIMIT ======")
    print(f"Reads te rreshtuara ne contig-un kryesor (consensus): {s['reads_used']} / {s['reads_total']} ({s['pct_reads_used']}%)")
    print(f"Nyje ne graf (2 orientime):     {s['nodes']}")
    print(f"Krahasime naive (n^2):          {s['naive_comparisons']}")
    print(f"Krahasime kandidate (indeks):   {s['candidate_comparisons']}")
    print(f"Overlap-e te verifikuara:       {s['overlaps']}")
    print(f"Gjatesia mesatare e overlap-it: {s['avg_overlap_len']}")
    print(f"Cilesia mesatare e overlap-it:  {s['avg_overlap_quality']}")
    print(f"Numri i contig-eve (draft):     {s['contigs']}")
    print(f"Gjatesia e rindertimit:         {s['reconstruction_length']} (referenca: {s['true_length']})")
    print(f"Bazat gjithsej ne contig-e:     {s['assembled_bases']}")
    print(f"Edit distance kundrejt mostres: {s['edit_distance_sample']}")
    print(f"Saktesia kundrejt mostres:      {s['accuracy']}")
    print(f"Edit distance lokal kundrejt references: {s['edit_distance_reference']}")
    print(f"Identiteti ne dritaren lokale te references: {s['accuracy_reference']}")
    print(f"Mbulimi i references nga contig-et e rreshtuara: {s['coverage_pct']}%")
    for label, key in (("Indeksim", "indexing_s"), ("Kandidatë", "candidates_s"),
                       ("Verifikim", "verification_s"), ("Montim", "assembly_s"),
                       ("Consensus", "consensus_s"), ("Krahasim me referencën", "reference_s")):
        print(f"Koha - {label}: {s['timings'][key]} s")
    if s["mutations_inserted"] is not None:
        print(f"Mutacione te futura:            {s['mutations_inserted']}")
        print(f"Mutacione te zbuluara sakte:    {s['mutations_correct']}")
        print(f"Pozitive te rreme / te humbura: {s['false_alarms']} / {s['missed']}")
    elif s["reference_available"]:
        print(f"Variante te raportuara:         {s['variants_reported']}")
    else:
        print("Variantet:                      nuk zbulohen pa reference")
    print(f"Koha e ekzekutimit:             {s['time_s']} s")
    print(f"Koha e pipeline-it (pa input):  {s['pipeline_time_s']} s")
    print(f"Koha e pergatitjes se inputit:  {s['input_time_s']} s")
    mem = s['peak_memory_mb']
    print(f"Memoria kulmore ({s['memory_method']}): {mem} MB" if mem is not None
          else "Memoria kulmore: nuk mund te matet ne kete platforme")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Rindertimi i genomit te ADN-se")
    ap.add_argument("--genome-len", type=int, default=333333)
    ap.add_argument("--reads", type=int, default=100000)
    ap.add_argument("--read-len", type=int, default=100)
    ap.add_argument("--error-rate", type=float, default=0.01)
    ap.add_argument("--k", type=int, default=12)
    ap.add_argument("--min-overlap", type=int, default=30)
    ap.add_argument("--max-error", type=float, default=0.08)
    ap.add_argument("--reads-file", help="Reads ne format FASTA/FASTQ, mundesisht .gz")
    ap.add_argument("--reference", help="Reference opsionale FASTA per raportimin e varianteve")
    ap.add_argument("--max-neighbors", type=int, default=20,
                    help="Kufiri i fqinjeve kandidate per orientim; 0 do te thote pa kufi")
    ap.add_argument("--len-jitter", type=int, default=0,
                    help="Luhatje maksimale e gjatesise se reads te simuluara")
    ap.add_argument("--dup-prob", type=float, default=0.0,
                    help="Probabiliteti i dublikimit te nje read-i te simuluar")
    ap.add_argument("--hot-fraction", type=float, default=0.0,
                    help="Pjesa e reads te simuluara nga rajoni i pare i genomit")
    args = ap.parse_args()

    corrected, final_rows, stats, output_contigs = run_pipeline(
        args.genome_len, args.reads, args.read_len, args.error_rate,
        args.k, args.min_overlap, args.max_error, args.reads_file, args.reference,
        args.max_neighbors or None, args.len_jitter, args.dup_prob, args.hot_fraction)
    print_report(stats)
    save_outputs(corrected, final_rows, output_contigs)
    print("U ruajten: reconstructed.fasta dhe variants_report.txt")
