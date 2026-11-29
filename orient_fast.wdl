version 1.0

## orient_fast.wdl
## Reverse-complements every sequence of an assembly FASTA whose best alignment to the
## reference is on the minus strand.
## FAST version: the FASTA is split and every sequence is processed in PARALLEL (scatter).

workflow OrientAssemblyFast {
  input {
    File assembly_fasta
    # Default reference: hg38 (Broad public copy, includes ALT/decoy contigs).
    File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
    String output_prefix = "oriented_fast"
    String minimap2_docker = "quay.io/biocontainers/minimap2:2.28--he4a0461_3"
    String python_docker = "python:3.11-slim"
    Int index_mem_gb = 32
    Int map_mem_gb = 16
  }

  call BuildIndex {
    input:
      reference_fasta = reference_fasta,
      docker_image = minimap2_docker,
      mem_gb = index_mem_gb
  }

  call SplitFasta {
    input:
      assembly_fasta = assembly_fasta,
      docker_image = python_docker
  }

  scatter (chunk in SplitFasta.chunks) {
    call AlignOne {
      input:
        query_fasta = chunk,
        ref_index = BuildIndex.index,
        docker_image = minimap2_docker,
        mem_gb = map_mem_gb
    }

    call OrientRecords {
      input:
        assembly_fasta = chunk,
        paf = AlignOne.paf,
        output_prefix = "oriented",
        docker_image = python_docker
    }
  }

  call Merge {
    input:
      fastas = OrientRecords.oriented_fasta,
      logs = OrientRecords.orientation_log,
      output_prefix = output_prefix,
      docker_image = python_docker
  }

  output {
    File oriented_fasta = Merge.merged_fasta
    File orientation_log = Merge.merged_log
  }
}

task BuildIndex {
  input {
    File reference_fasta
    String docker_image
    Int threads = 4
    Int mem_gb = 32
  }
  Int disk_gb = ceil(size(reference_fasta, "GB") * 4) + 20

  command <<<
    set -euo pipefail
    # Build the index once; every later minimap2 call only loads it.
    minimap2 -x asm10 -t ~{threads} -d reference.mmi "~{reference_fasta}"
  >>>

  output {
    File index = "reference.mmi"
  }

  runtime {
    docker: docker_image
    cpu: threads
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
  }
}


task SplitFasta {
  input {
    File assembly_fasta
    String docker_image
  }
  Int disk_gb = ceil(size(assembly_fasta, "GB") * 3) + 20

  command <<<
    set -euo pipefail
    mkdir -p chunks
    cat > split_fasta.py <<'PY'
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
    PY
    python3 split_fasta.py "~{assembly_fasta}"
  >>>

  output {
    Array[File] chunks = glob("chunks/seq_*.fasta")
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "4 GB"
    disks: "local-disk ~{disk_gb} HDD"
  }
}

task AlignOne {
  input {
    File query_fasta
    File ref_index
    String docker_image
    Int threads = 2
    Int mem_gb = 16
  }
  Int disk_gb = ceil(size(ref_index, "GB") * 2) + 20

  command <<<
    set -euo pipefail
    minimap2 -x asm10 --secondary=no -t ~{threads} "~{ref_index}" "~{query_fasta}" > aln.paf
  >>>

  output {
    File paf = "aln.paf"
  }

  runtime {
    docker: docker_image
    cpu: threads
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
  }
}

task OrientRecords {
  input {
    File assembly_fasta
    File paf
    String output_prefix
    String docker_image
    Int mem_gb = 8
  }
  Int disk_gb = ceil(size(assembly_fasta, "GB") * 4) + 20

  command <<<
    set -euo pipefail
    cat > orient.py <<'PY'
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
    PY
    python3 orient.py "~{assembly_fasta}" "~{paf}" "~{output_prefix}"
  >>>

  output {
    File oriented_fasta = "~{output_prefix}.fasta"
    File orientation_log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
  }
}

task Merge {
  input {
    Array[File] fastas
    Array[File] logs
    String output_prefix
    String docker_image
  }
  Int disk_gb = ceil(size(fastas, "GB") * 3) + 20

  command <<<
    set -euo pipefail
    cat ~{sep=" " fastas} > "~{output_prefix}.fasta"
    printf 'Sequence_ID\tLength\tMatches_plus\tMatches_minus\tAction\n' > "~{output_prefix}.log"
    for f in ~{sep=" " logs}; do
      tail -n +2 "$f" >> "~{output_prefix}.log"
    done
  >>>

  output {
    File merged_fasta = "~{output_prefix}.fasta"
    File merged_log = "~{output_prefix}.log"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "2 GB"
    disks: "local-disk ~{disk_gb} HDD"
  }
}
