import statistics
import sys
import matplotlib

matplotlib.use("Agg") 
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

def gc_content(seq):
    seq = seq.upper()
    count_g = seq.count("G")
    count_c = seq.count("C")
    count_n = seq.count("N")
    count_gc = count_g + count_c
    known_length = len(seq)-count_n

    if (known_length >0):
        return (count_gc/known_length)
    else:
        return 0

def read_fasta(path):
    name = None
    parts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)  
                parts = []
                name = line[1:]
            else:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts) 

def read_fastq(path):
    with open(path) as f:
        while True:
            header = f.readline().strip()
            if not header:
                break
            seq = f.readline().strip()
            f.readline()
            f.readline()
            yield header[1:], seq

def summarize(lengths, gcs):
    return {
        "records": len(lengths),
        "mean_gc": statistics.mean(gcs),
        "min_len": min(lengths),
        "max_len": max(lengths),
        "median_len": statistics.median(lengths),
    }

def detect_format(path):
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                return "fasta"
            if line.startswith("@"):
                return "fastq"
            if line:
                break
    raise ValueError("Unknown file format, expected FASTA or FASTQ")

def read_records(path):
    if detect_format(path) == "fasta":
        return read_fasta(path)
    return read_fastq(path)

def plot_histogram(values, xlabel, title, path, color):
    mean = statistics.mean(values)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.hist(values, bins=20, color=color, edgecolor="white")
    ax.axvline(mean, color="black", linestyle="--", linewidth=1,
               label=f"Mean {mean:.2f}")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Number of sequences")
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_histograms(lengths, gcs, prefix="output"):
    plot_histogram(gcs, "GC content", "GC content per sequence",
                   f"{prefix}_gc.png", "#2a7ab0")
    plot_histogram(lengths, "Sequence length", "Sequence length distribution",
                   f"{prefix}_lengths.png", "#c46a2d")

def main():
    if len(sys.argv) != 2:
        print("Usage py fasta_reader.py file")
        sys.exit(1)

    path = sys.argv[1]
    lengths = []
    gcs = []
    try:
        for name, seq in read_records(path):
            gc = gc_content(seq)
            lengths.append(len(seq))
            gcs.append(gc)
            print(name, len(seq), f"{gc:.3f}")
    except FileNotFoundError:
        print("File not found", path)
        sys.exit(1)
    except ValueError as error:
        print(error)
        sys.exit(1)

    if not lengths:
        print("No records found in the file")
        sys.exit(1)

    s = summarize(lengths, gcs)
    print()
    print("Records", s["records"])
    print("Mean GC", f"{s['mean_gc']:.3f}")
    print("Length min", s["min_len"], "max", s["max_len"],
          "median", s["median_len"])
    plot_histograms(lengths, gcs)
    print("Saved output_gc.png and output_lengths.png")


if __name__ == "__main__":
    main()