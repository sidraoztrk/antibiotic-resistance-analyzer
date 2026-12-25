"""Yapay dizilerle motor testleri (internet gerektirmez)."""
import io
import random

import pytest
from Bio.Seq import Seq

from analyzer import analyze, read_fasta

random.seed(1)


def dna(length):
    return "".join(random.choice("ACGT") for _ in range(length))


GENE = dna(900)
GENES = {"sul1": GENE}


def run(sequence):
    return analyze({"contig": sequence}, GENES)


def test_exact_gene_and_position():
    hit = run(dna(2000) + GENE + dna(2000))[0]
    assert (hit["start"], hit["end"], hit["strand"]) == (2001, 2900, "+")
    assert hit["identity"] == 100 and hit["coverage"] == 100


def test_reverse_strand():
    reverse = str(Seq(GENE).reverse_complement())
    assert run(dna(500) + reverse + dna(500))[0]["strand"] == "-"


def test_mutated_gene():
    mutated = list(GENE)
    for i in range(20, 900, 40):
        mutated[i] = "A" if mutated[i] != "A" else "C"
    hit = run(dna(500) + "".join(mutated) + dna(500))[0]
    assert 95 < hit["identity"] < 100


def test_two_copies():
    assert len(run(GENE + dna(1000) + GENE)) == 2


def test_negative_sample():
    assert run(dna(20000)) == []


def test_short_fragment_rejected():
    assert run(dna(500) + GENE[:300] + dna(500)) == []


@pytest.mark.parametrize("text", ["", "hello", ">x\nMKLVQ*\n"])
def test_invalid_files(text):
    with pytest.raises(ValueError):
        read_fasta(io.StringIO(text))
