import tempfile
import unittest
from pathlib import Path

from main import read_sequences, run_pipeline
from mutations import evaluate, mutate_genome, mutation_counts_for_length
from simulator import random_genome, simulate_reads


class MutationBudgetTests(unittest.TestCase):
    def test_budget_fits_genome_spacing(self):
        for genome_length in (80, 120, 180, 1000):
            with self.subTest(genome_length=genome_length):
                counts = mutation_counts_for_length(genome_length)
                capacity = max(0, (genome_length - 120) // 60 + 1)
                self.assertLessEqual(sum(counts), capacity)

    def test_short_genome_has_no_simulated_variants(self):
        self.assertEqual(mutation_counts_for_length(80), (0, 0, 0))


class PipelineTests(unittest.TestCase):
    def test_small_synthetic_genome_runs_without_mutation_budget_error(self):
        sequence, _, stats, contigs = run_pipeline(
            genome_len=100,
            num_reads=12,
            read_len=40,
            k=8,
            min_overlap=15,
        )

        self.assertTrue(sequence)
        self.assertTrue(contigs)
        self.assertEqual(stats["mutations_inserted"], 0)
        self.assertEqual(stats["reads_total"], 12)

    def test_reference_variants_are_reported_across_contigs(self):
        reference = random_genome(1200, seed=3)
        sample, truth = mutate_genome(reference, n_sub=2, n_ins=1, n_del=1, seed=8)
        reads = simulate_reads(sample, num_reads=180, read_len=100, error_rate=0.005, seed=11)

        with tempfile.TemporaryDirectory() as folder:
            reads_path = Path(folder) / "reads.fasta"
            reference_path = Path(folder) / "reference.fasta"
            reads_path.write_text(
                "".join(f">read_{index}\n{read}\n" for index, read in enumerate(reads)),
                encoding="ascii",
            )
            reference_path.write_text(f">reference\n{reference}\n", encoding="ascii")
            _, variants, stats, contigs = run_pipeline(
                reads_path=str(reads_path),
                reference_path=str(reference_path),
                k=12,
                min_overlap=30,
            )

        true_positives, false_positives, false_negatives = evaluate(
            [row[0] for row in variants], truth)
        self.assertGreater(len(contigs), 1)
        self.assertGreater(stats["coverage_pct"], 90)
        self.assertEqual(true_positives, len(truth))
        self.assertEqual(false_positives, 0)
        self.assertEqual(false_negatives, 0)

    def test_fastq_quality_scores_reach_the_consensus_pipeline(self):
        genome = random_genome(1200, seed=18)
        reads = simulate_reads(genome, num_reads=180, read_len=100, error_rate=0.005, seed=19)

        with tempfile.TemporaryDirectory() as folder:
            reads_path = Path(folder) / "reads.fastq"
            reads_path.write_text(
                "".join(
                    f"@read_{index}\n{read}\n+\n{'I' * len(read)}\n"
                    for index, read in enumerate(reads)
                ),
                encoding="ascii",
            )
            sequences, qualities = read_sequences(str(reads_path), return_qualities=True)
            self.assertEqual(sequences, reads)
            self.assertEqual(qualities, ["I" * len(read) for read in reads])

            _, _, stats, _ = run_pipeline(
                reads_path=str(reads_path),
                k=12,
                min_overlap=30,
            )

        self.assertEqual(stats["reads_total"], len(reads))
        self.assertGreater(stats["reads_used"], 0)


if __name__ == "__main__":
    unittest.main()
