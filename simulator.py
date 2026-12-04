import random

def random_genome(length, seed=42, rng=None):
    if length <= 0:
        raise ValueError("length duhet te jete pozitiv")
    rng = rng or random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def genome_with_repeats(length, repeat_len=300, copies=3, seed=42):
    """Krijon genom demonstrues me një segment të përsëritur në disa lokacione."""
    if length < 1000 or repeat_len <= 0 or copies < 2:
        raise ValueError("Kërkohet length >= 1000, repeat_len pozitiv dhe copies >= 2")
    if repeat_len * copies > length // 2:
        raise ValueError("Përsëritjet janë shumë të gjata për gjatësinë e genomit")
    rng = random.Random(seed)
    genome = random_genome(length, rng=rng)
    unit = genome[100:100 + repeat_len]
    for i in range(1, copies):
        pos = 100 + i * (length // copies)
        genome = genome[:pos] + unit + genome[pos + repeat_len:]
    return genome

def reverse_complement(seq):
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    return "".join(comp[b] for b in reversed(seq))

def add_errors(read, error_rate, rng=None):
    if not 0 <= error_rate <= 1:
        raise ValueError("error_rate duhet te jete nga 0 deri ne 1")
    rng = rng or random.Random()
    result = []
    for base in read:
        r = rng.random()
        if r < error_rate / 3:            
            result.append(rng.choice([b for b in "ACGT" if b != base]))
        elif r < 2 * error_rate / 3:      
            result.append(base)
            result.append(rng.choice("ACGT"))
        elif r < error_rate:              
            continue
        else:
            result.append(base)
    return "".join(result)

def simulate_reads(genome, num_reads, read_len=100, error_rate=0.01, rc_prob=0.5, seed=42, rng=None,
                   len_jitter=0, dup_prob=0.0, hot_fraction=0.0):
    if num_reads < 0:
        raise ValueError("num_reads nuk mund te jete negativ")
    if read_len <= 0:
        raise ValueError("read_len duhet te jete pozitiv")
    if read_len > len(genome):
        raise ValueError("read_len nuk mund te jete me i madh se gjatesia e genomit")
    if not 0 <= error_rate <= 1:
        raise ValueError("error_rate duhet te jete nga 0 deri ne 1")
    if not 0 <= rc_prob <= 1:
        raise ValueError("rc_prob duhet te jete nga 0 deri ne 1")
    if len_jitter < 0:
        raise ValueError("len_jitter nuk mund te jete negativ")
    if not 0 <= dup_prob <= 1 or not 0 <= hot_fraction <= 1:
        raise ValueError("dup_prob dhe hot_fraction duhet te jene nga 0 deri ne 1")
    if set(genome) - set("ACGT"):
        raise ValueError("genome duhet te permbaje vetem bazat A, C, G dhe T")
    rng = rng or random.Random(seed)
    reads = []
    for _ in range(num_reads):
        if dup_prob and reads and rng.random() < dup_prob:
            reads.append(rng.choice(reads))
            continue
        length = read_len + (rng.randint(-len_jitter, len_jitter) if len_jitter else 0)
        length = max(30, min(length, len(genome)))
        if hot_fraction and rng.random() < hot_fraction:
            hot_end = max(0, len(genome) // 10 - length)
            start = rng.randint(0, hot_end)
        else:
            start = rng.randint(0, len(genome) - length)
        read = genome[start:start + length]
        read = add_errors(read, error_rate, rng)
        if rng.random() < rc_prob:
            read = reverse_complement(read)
        reads.append(read)
    return reads

if __name__ == "__main__":
    genome = random_genome(2000)
    reads = simulate_reads(genome, num_reads=300)
    print("Gjatesia e genomit:", len(genome))
    print("Numri i reads:", len(reads))
    print("Read-i i pare:", reads[0])
