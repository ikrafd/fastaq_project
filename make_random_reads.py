import random

random.seed(1)
with open("data/random_reads.fasta", "w") as f:
    for i in range(1, 1001):
        length = random.randint(50, 150)
        seq = "".join(random.choices("ACGT", weights=[3, 2, 2, 3], k=length))
        f.write(f">read{i}\n{seq}\n")