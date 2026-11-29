import gzip
import sys
from collections import defaultdict

fasta_path, paf_path, prefix = sys.argv[1:4]

# Complement table including IUPAC ambiguity codes (hg38 contains R, Y, K, M, S, W, B ...).
COMP = str.maketrans("ACGTRYKMBDHVSWNacgtrykmbdhvswn",
                     "TGCAYRMKVHDBSWNtgcayrmkvhdbswn")

# Sum of residue matches (PAF column 10) per query and strand.
score = defaultdict(lambda: {"+": 0, "-": 0})
with open(paf_path) as paf:
    for line in paf:
        p = line.rstrip("\n").split("\t")
        if len(p) < 12:
            continue
        score[p[0]][p[4]] += int(p[9])

def records(path):
    opener = gzip.open if path.endswith(".gz") else open
    header, chunks = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line, []
            elif line.strip():
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)

with open(prefix + ".fasta", "w") as out, open(prefix + ".log", "w") as log:
    log.write("Sequence_ID\tLength\tMatches_plus\tMatches_minus\tAction\n")
    for header, seq in records(fasta_path):
        sid = header[1:].split()[0]
        s = score.get(sid)
        plus = s["+"] if s else 0
        minus = s["-"] if s else 0
        if plus == 0 and minus == 0:
            action = "NO_ALIGNMENT_KEPT"
        elif minus > plus:
            action = "REVERSE_COMPLEMENTED"
            seq = seq.translate(COMP)[::-1]
        else:
            action = "KEPT_ORIGINAL"
        out.write(header + "\n")
        for i in range(0, len(seq), 80):
            out.write(seq[i:i + 80] + "\n")
        log.write("%s\t%d\t%d\t%d\t%s\n" % (sid, len(seq), plus, minus, action))
