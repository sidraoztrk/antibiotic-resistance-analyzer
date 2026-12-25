"""Referans gen dizilerini NCBI AMRFinderPlus veritabanından indirir (bir kez çalıştırılır)."""
import io
from pathlib import Path
from urllib.request import urlopen

from Bio import SeqIO

from analyzer import DRUGS

URL = ("https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/"
       "AMRFinderPlus/database/latest/AMR_CDS.fa")


def main():
    print("NCBI veritabanı indiriliyor...")
    with urlopen(URL, timeout=120) as response:
        text = response.read().decode()

    selected = {}
    for record in SeqIO.parse(io.StringIO(text), "fasta"):
        # gen adı, başlık satırında | ile ayrılan alanlardan biridir
        fields = record.description.split("|")
        for gene in DRUGS:
            if gene in fields and gene not in selected:
                record.id, record.description = gene, ""
                selected[gene] = record

    output = Path(__file__).parent / "data" / "genes.fasta"
    output.parent.mkdir(exist_ok=True)
    SeqIO.write(selected.values(), output, "fasta")
    print(f"{len(DRUGS)} genden {len(selected)} tanesi kaydedildi: {output}")
    missing = sorted(set(DRUGS) - set(selected))
    if missing:
        print("Eksik genler:", ", ".join(missing))


if __name__ == "__main__":
    main()
