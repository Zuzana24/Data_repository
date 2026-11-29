import gzip
import sys

src = sys.argv[1]
opener = gzip.open if src.endswith(".gz") else open
n = 0
out = None
with opener(src, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            if out:
                out.close()
            n += 1
            out = open("chunks/seq_%06d.fasta" % n, "w")
        if out and line.strip():
            out.write(line if line.endswith("\n") else line + "\n")
if out:
    out.close()
if n == 0:
    sys.exit("No sequences found in the input FASTA")
print("sequences:", n)
