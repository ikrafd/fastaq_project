import pytest
from fasta_reader import gc_content, read_fasta, summarize, read_fastq, detect_format, plot_histograms

from pathlib import Path

DATA = Path(__file__).parent / "data"

def test_all_gc():
    assert gc_content("ggcc") == 1

def test_bigger():
    assert gc_content("GGCC") == 1

def test_all_at():
    assert gc_content("AATT") == 0

def test_empty():
    assert gc_content("") == 0

def test_combine():
    assert gc_content("gatc") == 0.5

def test_with_n():
    assert gc_content("agnct") == 0.5

def test_full_n():
    assert gc_content("nnnn") == 0

def test_read_fasta_names():
    records = list(read_fasta(DATA / "rosalinda.fasta"))
    names = [name for name, seq in records]
    assert names == ["Taxon1", "Taxon2", "Taxon3"]

def test_read_fasta_count():
    records = list(read_fasta(DATA / "rosalinda.fasta"))
    assert len(records) == 3

def test_read_fasta_lens():
    records = list(read_fasta(DATA / "rosalinda.fasta"))
    lens = [len(seq) for name, seq in records]
    assert lens == [80, 84, 87]

def test_read_fasta_gc():
    records = list(read_fasta(DATA / "rosalinda.fasta"))
    gcs = [gc_content(seq) for name, seq in records]
    assert gcs == pytest.approx([43 / 80, 45 / 84, 53 / 87])

def test_example_fasta_gc():
    records = list(read_fasta(DATA / "example.fasta"))
    gcs = [gc_content(seq) for name, seq in records]
    assert gcs == pytest.approx([13 / 25, 15 / 25, 18 / 25])

def test_summarize():
    s = summarize([2, 4, 6], [0.0, 0.5, 1.0])
    assert s["records"] == 3
    assert s["mean_gc"] == pytest.approx(0.5)
    assert s["min_len"] == 2
    assert s["max_len"] == 6
    assert s["median_len"] == 4

def test_summarize_even_count():
    s = summarize([2, 4], [0.0, 1.0])
    assert s["median_len"] == 3
    assert s["mean_gc"] == pytest.approx(0.5)


def test_read_fastq_names_and_lengths():
    records = list(read_fastq(DATA /"example.fastq"))
    assert [name for name, seq in records] == [
        "EAS54_6_R1_2_1_413_324",
        "EAS54_6_R1_2_1_540_792",
        "EAS54_6_R1_2_1_443_348",
    ]
    assert [len(seq) for name, seq in records] == [25, 25, 25]


def test_fasta_and_fastq_give_same_records():
    assert list(read_fasta(DATA / "example.fasta")) == list(read_fastq(DATA / "example.fastq"))


def test_read_solexa_fastq():
    records = list(read_fastq(DATA / "solexa_example.fastq"))
    assert len(records) == 5
    assert records[0][0] == "SLXA-B3_649_FC8437_R1_1_1_610_79"
    assert [len(seq) for name, seq in records] == [25] * 5
    gcs = [gc_content(seq) for name, seq in records]
    assert gcs == pytest.approx([10 / 25, 8 / 25, 13 / 25, 8 / 25, 7 / 25])


def test_read_fastq_quality_starts_with_at(tmp_path):
    path = tmp_path / "quality_at.fastq"
    path.write_text("@r1\nACGT\n+\n@@@@\n")
    assert list(read_fastq(path)) == [("r1", "ACGT")]


def test_read_fastq_trailing_blank_line(tmp_path):
    path = tmp_path / "trailing.fastq"
    path.write_text("@r1\nACGT\n+\nIIII\n\n")
    assert list(read_fastq(path)) == [("r1", "ACGT")]

def test_detect_format():
    assert detect_format(DATA / "example.fasta") == "fasta"
    assert detect_format(DATA / "example.fastq") == "fastq"

def test_detect_format_unknown(tmp_path):
    path = tmp_path / "bad.txt"
    path.write_text("hello\n")
    with pytest.raises(ValueError):
        detect_format(path)

def test_plot_histograms_creates_files(tmp_path):
    prefix = str(tmp_path / "out")
    plot_histograms([2, 4, 6], [0.0, 0.5, 1.0], prefix)
    assert (tmp_path / "out_gc.png").exists()
    assert (tmp_path / "out_lengths.png").exists()