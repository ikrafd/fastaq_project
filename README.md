# FASTA and FASTQ parser

## About

This small Python tool reads sequencing files in FASTA or FASTQ format and describes what they contain. Every sequence receives a length and a GC content value, while the whole file receives a short summary and two histograms. The file type is recognised from the first non-empty line, so one command handles both kinds of input.

GC content is the share of G and C letters in a sequence. It differs between organisms and helps to notice unusual data, for example a contaminated sample.

## Requirements

Python 3, matplotlib and pytest are needed.

```
py -m pip install matplotlib pytest
```

## Usage

```
py fasta_reader.py data/example.fasta
py fasta_reader.py data/example.fastq
```

The path of the file is the only argument. Each record produces one line with its name, length and GC content, rounded to three decimal places. A summary follows with the record count, the mean GC content and the minimum, maximum and median length. Two histograms are saved in the current folder as `output_gc.png` and `output_lengths.png`, and a dashed line on each of them marks the mean.

Example output for `data/rosalinda.fasta`

```
Taxon1 80 0.537
Taxon2 84 0.536
Taxon3 87 0.609

Records 3
Mean GC 0.561
Length min 80 max 87 median 84
Saved output_gc.png and output_lengths.png
```

A missing file or an unrecognised file type produces a short error message instead of a long traceback.

## Example files

The `data` folder holds a few small files for trying the program out.

- `example.fasta` and `example.fastq` contain the same three short reads and come from the test files of Biopython (folder Tests/Quality).
- `rosalinda.fasta` has three multi-line records adapted from the sample dataset of the Rosalind problem Computing GC Content. The names were changed to Taxon1, Taxon2 and Taxon3.
- `solexa_example.fastq` is an additional FASTQ example with the older Solexa style of quality values.

A larger file with 1000 random reads of 50 to 150 bases can be generated for trying the histograms. It is saved as `data/random_reads.fasta` and is not kept in the repository.

```
py make_random_reads.py
py fasta_reader.py data/random_reads.fasta
```

## Decisions

- G and C are counted among all letters except N, because N marks a base that could not be determined and says nothing about composition.
- Lowercase letters are treated as uppercase.
- A sequence without any known letter gets a GC content of 0.
- FASTA sequences split over several lines are joined, and blank lines are skipped.
- FASTQ records are read in blocks of four lines, since a quality line may begin with the same symbol as a header. The quality values are skipped, because the task needs only sequence lengths and GC content.
- Records are handed over one by one by a generator, so a file is never loaded into memory as a whole.
- Printed values are rounded, while the calculations keep full precision.

## Tests

```
py -m pytest
```

The tests cover the GC calculation, including lowercase letters, the letter N and empty input. They also check the reading of both formats, the GC values of the example files against values counted by hand, the detection of the file type, the summary and the creation of the image files.

## Limitations

- Compressed gz files are not supported.
- Lengths and GC values of all records stay in memory until the summary and the plots are ready.
- Quality values in FASTQ files are ignored.
- Beyond the recognition of the file type, a damaged file is not checked record by record.