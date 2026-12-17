def read_fasta (path):
    with open(path) as f:
        for line in f:
            line = line.strip()
            print(line)


if __name__ == "__main__":
    read_fasta("example.fasta")