"""FASTA dosyalarında antibiyotik direnç genlerini tespit eden analiz motoru.

Adımlar: 1) Dosyaların okunması  2) Aday bölgeler için hızlı k-mer araması
         3) Smith-Waterman yerel hizalaması  4) Benzerlik ve kapsama hesabı
"""
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

KMER = 15        # hızlı aramada kullanılan k-mer uzunluğu
MIN_SEEDS = 3    # bir bölgenin aday sayılması için en az ortak k-mer
PAD = 50         # hizalamadan önce aday bölgeye eklenen bazlar

# gen -> direnç ile ilişkili antibiyotik grubu
DRUGS = {
    "blaTEM-1": "Penisilinler (örn. ampisilin)",
    "blaCTX-M-15": "Geniş spektrumlu sefalosporinler",
    "blaNDM-1": "Karbapenemler ve diğer beta-laktamlar",
    "blaKPC-2": "Karbapenemler ve diğer beta-laktamlar",
    "blaOXA-48": "Karbapenemler (zayıf hidroliz)",
    "tet(A)": "Tetrasiklinler",
    "tet(B)": "Tetrasiklinler",
    "sul1": "Sülfonamidler",
    "sul2": "Sülfonamidler",
    "dfrA17": "Trimetoprim",
    "qnrS1": "Kinolonlar (azalmış duyarlılık)",
    "mcr-1.1": "Kolistin",
}


def read_fasta(source):
    """FASTA dosyasını (yol veya açık dosya) okur ve doğrular."""
    records = list(SeqIO.parse(source, "fasta"))
    if not records:
        raise ValueError("Dosya boş veya FASTA formatında değil.")
    sequences = {}
    for record in records:
        sequence = str(record.seq).upper()
        if not sequence or set(sequence) - set("ACGTRYSWKMBDHVN"):
            raise ValueError(f"'{record.id}' geçerli bir DNA dizisi değil.")
        if record.id in sequences:
            raise ValueError(f"Tekrarlanan dizi adı: {record.id}")
        sequences[record.id] = sequence
    return sequences


def build_index(genes):
    """İndeks: her k-mer -> genlerdeki konumları (iki zincirde de)."""
    index = defaultdict(list)
    oriented = {}
    for name, sequence in genes.items():
        for strand, seq in (("+", sequence), ("-", str(Seq(sequence).reverse_complement()))):
            oriented[name, strand] = seq
            for i in range(len(seq) - KMER + 1):
                index[seq[i:i + KMER]].append((name, strand, i))
    return index, oriented


def find_candidates(contig, index):
    """Gen içerme olasılığı olan bölgeleri döndürür."""
    diagonals = defaultdict(list)
    for pos in range(len(contig) - KMER + 1):
        for name, strand, gene_pos in index.get(contig[pos:pos + KMER], ()):
            # köşegen = genin dizideki tahmini başlangıcı
            diagonals[name, strand].append(pos - gene_pos)

    for key, values in diagonals.items():
        values.sort()
        group = [values[0]]
        for value in values[1:] + [None]:
            # yakın köşegenler aynı gen kopyasına aittir
            if value is not None and value - group[-1] <= PAD:
                group.append(value)
                continue
            if len(group) >= MIN_SEEDS:
                yield key, group[0], group[-1]
            if value is not None:
                group = [value]


def make_aligner():
    """Smith-Waterman (yerel hizalama) ayarları."""
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -2
    return aligner


def analyze(genome, genes, min_identity=90.0, min_coverage=60.0):
    """Referans genleri genom içinde arar.

    genome ve genes: {ad: dizi} sözlükleri. Sonuç listesi döndürür.
    """
    index, oriented = build_index(genes)
    aligner = make_aligner()
    hits = []
    for contig_name, contig in genome.items():
        for (gene, strand), first, last in find_candidates(contig, index):
            query = oriented[gene, strand]
            start = max(0, first - PAD)
            end = min(len(contig), last + len(query) + PAD)
            alignment = aligner.align(contig[start:end], query)[0]

            target_row, query_row = alignment[0], alignment[1]
            matches = sum(a == b for a, b in zip(target_row, query_row))
            identity = 100 * matches / len(target_row)
            coverage = 100 * (len(query_row) - query_row.count("-")) / len(query)
            if identity >= min_identity and coverage >= min_coverage:
                hits.append({
                    "gene": gene,
                    "antibiotics": DRUGS.get(gene, "Bilinmiyor"),
                    "contig": contig_name,
                    "start": start + int(alignment.coordinates[0][0]) + 1,
                    "end": start + int(alignment.coordinates[0][-1]),
                    "strand": strand,
                    "identity": round(identity, 2),
                    "coverage": round(coverage, 2),
                })
    return sorted(hits, key=lambda h: (h["contig"], h["start"]))


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 2:
        sys.exit("Kullanım: python analyzer.py genome.fasta")
    database = Path(__file__).parent / "data" / "genes.fasta"
    try:
        results = analyze(read_fasta(sys.argv[1]), read_fasta(database))
    except (OSError, ValueError) as error:
        sys.exit(f"Hata: {error}")
    for hit in results:
        print(hit)
    print(f"{len(results)} direnç geni bulundu.")
