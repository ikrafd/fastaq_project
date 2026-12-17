import pytest
from fasta_reader import gc_content, read_fasta

def test_all_gc():
    assert gc_content("ggcc") == 1

def test_bigger():
    assert gc_content("GGCC") == 1

def test_all_at():
    assert gc_content("AATT") == 0

def test_empty():
    assert gc_content(" ") == 0

def test_combine():
    assert gc_content("gatc") == 0.5

def test_with_n():
    assert gc_content("agnct") == 0.5

def test_full_n():
    assert gc_content("nnnn") == 0

def test_read_fasta_names():
    records = list(read_fasta("rosalinda.fasta"))
    names = [name for name, seq in records]
    assert names == ["Taxon1", "Taxon2", "Taxon3"]

def test_read_fasta_counr():
    records = list(read_fasta("rosalinda.fasta"))
    assert len(records) == 3

def test_read_fasta_lens():
    records = list(read_fasta("rosalinda.fasta"))
    lens = [len(seq) for name, seq in records]
    assert lens == [80, 84, 87]