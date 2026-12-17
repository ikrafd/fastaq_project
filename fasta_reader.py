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
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)  
                parts = []
                name = line[1:]
            else:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts) 

if __name__ == "__main__":
    for name, seq in read_fasta("rosalinda.fasta"):
        gc = gc_content(seq)
        print(name, f"{gc:.3f}")