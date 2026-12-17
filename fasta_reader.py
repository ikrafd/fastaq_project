import statistics
import sys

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
            print(name, f"{gc:.3f}")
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


if __name__ == "__main__":
    main()