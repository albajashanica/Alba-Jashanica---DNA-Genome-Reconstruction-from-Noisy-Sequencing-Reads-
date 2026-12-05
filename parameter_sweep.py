"""Krahason vlerat k ne te njejtin skenar sintetik dhe ruan rezultatet ne CSV."""
import argparse
import csv
from itertools import product

from scalability import run_size


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reads", type=int, default=1200)
    parser.add_argument("--ks", nargs="+", type=int, default=[10, 12, 14, 16])
    parser.add_argument("--min-overlaps", nargs="+", type=int, default=[30])
    parser.add_argument("--max-overlap-errors", nargs="+", type=float, default=[0.08])
    parser.add_argument("--coverage", type=int, default=30)
    parser.add_argument("--read-len", type=int, default=100)
    parser.add_argument("--error-rate", type=float, default=0.01)
    parser.add_argument("--out", default="parameter_sweep.csv")
    args = parser.parse_args()

    results = []
    if not args.ks or not args.min_overlaps or not args.max_overlap_errors:
        raise ValueError("Jep të paktën një vlerë për secilin parametër")
    for k, min_overlap, max_overlap_error in product(
            args.ks, args.min_overlaps, args.max_overlap_errors):
        print(
            f"Po provohet k={k}, min_overlap={min_overlap}, "
            f"max_error={max_overlap_error} me {args.reads:,} reads...",
            flush=True,
        )
        result = run_size(
            args.reads, coverage=args.coverage, read_len=args.read_len,
            k=k, error_rate=args.error_rate, do_consensus=True,
            var_limit=args.reads, min_overlap=min_overlap,
            max_overlap_error=max_overlap_error,
        )
        results.append({
            "k": k,
            "min_overlap": min_overlap,
            "max_overlap_error": max_overlap_error,
            **result,
        })
        print(
            f"k={k}, min_overlap={min_overlap}, max_error={max_overlap_error}: "
            f"contigs={result['contigs']}, N50={result['n50']}, "
            f"contig_me_i_gjate={result['longest_pct']}%, "
            f"reads_te_perdorura={result['reads_used_pct']}%, "
            f"saktesia={result['accuracy']}, "
            f"variante={result['variants_correct']}/{result['mutations_true']}, "
            f"koha={result['t_total']} s",
            flush=True,
        )

    if not results:
        raise ValueError("Jep te pakten nje vlere k")
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    print("U ruajten rezultatet:", args.out)


if __name__ == "__main__":
    main()
