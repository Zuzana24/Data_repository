#!/bin/bash
# Local test of the orientation logic (the same commands as in the WDL, without Terra/Docker).
# Usage: bash test_local.sh assembly.fasta reference.fa
# Needs in PATH: minimap2, python3.  Files orient.py and split_fasta.py must be in this folder.
set -euo pipefail
ASM=$1
REF=$2
rm -rf chunks all.paf ref.mmi oriented_local.* check.paf
mkdir -p chunks

echo "== 1. index (once)"
minimap2 -x asm10 -d ref.mmi "$REF"

echo "== 2. split FASTA into single-sequence files"
python3 split_fasta.py "$ASM"

echo "== 3. align sequence by sequence (the SLOW, linear way)"
: > all.paf
for f in chunks/seq_*.fasta; do
  minimap2 -x asm10 --secondary=no -t 2 ref.mmi "$f" >> all.paf
done

echo "== 4. orient"
python3 orient.py "$ASM" all.paf oriented_local
cat oriented_local.log

echo "== 5. check: re-align the oriented assembly, no sequence may stay on the minus strand"
minimap2 -x asm10 --secondary=no -t 2 ref.mmi oriented_local.fasta > check.paf
awk '{m[$1,$5]+=$10; q[$1]=1}
     END{bad=0; for(i in q){ if(m[i,"-"]>m[i,"+"]){print "STILL MINUS:", i; bad=1} else print "OK (+):", i }
         exit bad}' check.paf
echo "TEST PASSED"
