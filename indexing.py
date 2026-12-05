from simulator import reverse_complement

def build_oriented_reads(reads):
    oriented = []
    for i, r in enumerate(reads):
        oriented.append((i, "+", r))
        oriented.append((i, "-", reverse_complement(r)))
    return oriented

def build_kmer_index(oriented, k, max_occurrences=200):
    """Nderton indeks te permbysur dhe heq k-mer-at qe perseriten shpesh.

    K-mer-at e zakonshem krijojne lista shume te medha kandidatesh dhe shpesh
    gjenden ne perseritje ku pozicioni i read-it nuk percaktohet ne menyre unike.
    Heqja e ketyre grupeve kufizon gjenerimin e kandidateve; kufiri mund te rritet
    kur zbulimi i perseritjeve ka me shume rendesi se shpejtesia.
    """
    if k < 1:
        raise ValueError("k duhet te jete pozitiv")
    if max_occurrences < 1:
        raise ValueError("max_occurrences duhet te jete pozitiv")
    index = {}
    repetitive = set()
    for node_id, (_, _, seq) in enumerate(oriented):
        for pos in range(len(seq) - k + 1):
            mer = seq[pos:pos + k]
            if mer in repetitive:
                continue
            hits = index.get(mer)
            if hits is None:
                hits = []
                index[mer] = hits
            hits.append((node_id, pos))
            if len(hits) > max_occurrences:
                del index[mer]
                repetitive.add(mer)
    return index

