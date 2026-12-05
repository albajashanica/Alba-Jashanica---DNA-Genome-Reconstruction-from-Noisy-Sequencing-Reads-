import argparse
import csv
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from scalability import analyze_scaling


def load_results(path):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"Nuk u gjetën rezultate në {path}")
    if "consensus" not in rows[0]:
        raise ValueError("CSV-ja duhet të ketë kolonën 'consensus'; rigjenero benchmark-un")

    modes = {row["consensus"].strip().lower() for row in rows}
    if len(modes) != 1:
        raise ValueError(
            "Grafiku kërkon një CSV me të njëjtin konfigurim consensus për çdo madhësi. "
            "Gjenero veçmas benchmark-un me ose pa --no-consensus."
        )
    memory_methods = {row.get("memory_method", "unknown") for row in rows}
    if len(memory_methods) != 1:
        raise ValueError(
            "CSV-ja përmban metoda të ndryshme të memories; rigjenero benchmark-un "
            "me versionin aktual të scalability.py."
        )
    return rows, modes.pop() == "true"


def main():
    parser = argparse.ArgumentParser(
        description="Vizaton vetëm rezultate scalability me konfigurim konsistent."
    )
    parser.add_argument("--input", default="scalability_no_consensus.csv")
    parser.add_argument("--output", default="scalability.png")
    args = parser.parse_args()

    rows, consensus_enabled = load_results(args.input)
    reads = [int(row["reads"]) for row in rows]
    naive = [int(row["naive"]) for row in rows]
    candidates = [int(row["candidates"]) for row in rows]
    times = [float(row["t_total"]) for row in rows]

    if len(rows) >= 6:
        analyze_scaling([
            {"reads": int(row["reads"]), "naive": int(row["naive"]),
             "candidates": int(row["candidates"]), "t_total": float(row["t_total"]),
             "memory_mb": float(row["memory_mb"])}
            for row in rows
        ])
    else:
        print("Alpha nuk raportohet: duhen të paktën 6 madhësi dataset-i.")

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    axes[0].loglog(reads, naive, "o-", label="Krahasime naive teorike (n²)")
    axes[0].loglog(reads, candidates, "s-", label="Kandidatë nga indeksi k-mer")
    axes[0].set_title("Kandidatët kundrejt krahasimeve naive")
    axes[0].set_xlabel("Numri i reads")
    axes[0].set_ylabel("Krahasime (shkallë logaritmike)")
    axes[0].legend()
    axes[0].grid(True, which="both", alpha=0.3)

    axes[1].plot(reads, times, "o-", label="Koha e matur")
    axes[1].set_title("Koha e ekzekutimit")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("Numri i reads")
    axes[1].set_ylabel("Sekonda")
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)

    memory_groups = defaultdict(list)
    for row in rows:
        method = row.get("memory_method", "unknown")
        memory_groups[method].append((int(row["reads"]), float(row["memory_mb"])))
    for method, points in sorted(memory_groups.items()):
        points.sort()
        if len(memory_groups) == 1:
            axes[2].plot([point[0] for point in points], [point[1] for point in points],
                         "o-", label=f"Memoria kulmore ({method})")
        else:
            axes[2].scatter(
                [point[0] for point in points],
                [point[1] for point in points],
                label=f"Memoria kulmore ({method})",
            )
    axes[2].set_title("Memoria kulmore e procesit")
    axes[2].set_xscale("log")
    axes[2].set_xlabel("Numri i reads")
    axes[2].set_ylabel("MB")
    axes[2].legend()
    axes[2].grid(True, alpha=0.3)

    mode_label = "me consensus" if consensus_enabled else "pa consensus"
    fig.suptitle(f"Shkallëzueshmëria — benchmark {mode_label}")
    labels = [f"{value:,}" for value in reads]
    for axis in axes:
        axis.set_xticks(reads)
        axis.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    axes[0].xaxis.set_minor_formatter(NullFormatter())

    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
    print(f"U ruajt: {args.output}")


if __name__ == "__main__":
    main()
