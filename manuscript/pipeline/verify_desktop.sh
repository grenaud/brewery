#!/usr/bin/env bash
# verify_desktop.sh -- the author's own check of one GRCh38 result, ON THE DESKTOP (2026-11-25).
# Dataset: hg38_divhigh_dmghigh (Neanderthal divergence, high damage; 1,925,409 endogenous and 8,000,000 bacterial
# molecules). Aligns it with bwa aln -n 0.01 -o 2 -l 16500 + samse and with BreWeRY (paper binary 16a9bed, defaults),
# each timed with /usr/bin/time -v into a file, then counts the reads with an independent check written for this
# script (not the paper's evaluator): an endogenous read is correct if its contig matches the truth and its start or
# end is within 10 bp of the true one.
#
#   bash verify_desktop.sh fetch      copy the indexes, reads, truth and binaries from the server (about 8 GB)
#   bash verify_desktop.sh run        align and check (T=6 threads by default, as in the paper; about 1.5 h)
#
# Everything lives in ~/brewery_verify; nothing else on the desktop is touched.
set -euo pipefail
SERVER=${SERVER:?set SERVER=user@host, the machine that holds the data}
KEY=${KEY:-$HOME/.ssh/id_ed25519}
P=/home/gabriel/projects/BreWeRY/data/paper
DS=hg38_divhigh_dmghigh
V=$HOME/brewery_verify
T=${T:-6}
mkdir -p "$V"
cd "$V"

if [ "${1:-}" = fetch ]; then
  R() { rsync -e "ssh -i $KEY" -a --info=progress2 "$@"; }
  mkdir -p idx/bwa idx/brewery data bin
  # the FASTA files are left out: neither bwa aln/samse nor brewery aln reads them
  R --exclude=ref.fa --exclude='*.log' --exclude='*.time' "$SERVER:$P/idx/hg38/bwa/" idx/bwa/
  R --exclude=ref.fa --exclude=ref.fa.fai --exclude='*.log' --exclude='*.time' "$SERVER:$P/idx/hg38/brewery/" idx/brewery/
  R -L "$SERVER:$P/sim/hg38/$DS/merged.fq.gz" "$SERVER:$P/sim/hg38/$DS/truth.tsv.gz" data/
  R "$SERVER:/home/gabriel/projects/BreWeRY/build-paper/brewery" "$SERVER:/home/gabriel/Software/bwa/bwa-0.7.19/bwa" bin/
  echo "fetched into $V; now: bash $0 run"
  exit 0
fi

[ "${1:-}" = run ] || { echo "usage: bash $0 fetch|run"; exit 1; }
/usr/bin/time --version 2>&1 | grep -q GNU || { echo "/usr/bin/time is not GNU time (sudo apt install time)"; exit 1; }
for f in idx/bwa/ref.sa idx/brewery/ref.rysa data/merged.fq.gz data/truth.tsv.gz bin/brewery bin/bwa; do
  [ -s "$f" ] || { echo "missing $V/$f: run  bash $0 fetch  first"; exit 1; }
done
R=data/merged.fq.gz

echo "[$(date '+%F %T')] bwa aln (aDNA parameters), $T threads"
/usr/bin/time -v -o time.bwa_aln.txt bin/bwa aln -t "$T" -n 0.01 -o 2 -l 16500 idx/bwa/ref "$R" > bwa.sai 2> bwa_aln.log
/usr/bin/time -v -o time.bwa_samse.txt bin/bwa samse idx/bwa/ref bwa.sai "$R" > bwa.sam 2> bwa_samse.log

echo "[$(date '+%F %T')] BreWeRY (defaults: -n 0.02 -o 2 -l 16500, damage model estimated from the reads), $T threads"
/usr/bin/time -v -o time.brewery.txt bin/brewery aln -t "$T" --sam -f brewery.sam idx/brewery/ref "$R" 2> brewery.log

echo "[$(date '+%F %T')] independent check"
python3 - data/truth.tsv.gz bwa.sam brewery.sam > results.txt <<'EOF'
import gzip, re, sys
# truth: id, src (endo or bXX), contig, strand, start, end (0-based, half-open)
truth = {}
with gzip.open(sys.argv[1], "rt") as fh:
    next(fh)
    for line in fh:
        f = line.split("\t", 6)
        truth[f[0]] = (f[1] == "endo", f[2], int(f[4]), int(f[5]))
n_endo = sum(1 for v in truth.values() if v[0])
print("truth: %d endogenous and %d bacterial molecules (1,925,409 endogenous reads survive simulation and merging)" % (n_endo, len(truth) - n_endo))
print("%-8s %16s %16s %16s" % ("aligner", "endo_correct_q25", "endo_wrong_q25", "bact_q25"))
for sam, name in ((sys.argv[2], "bwa_aln"), (sys.argv[3], "brewery")):
    ok = wrong = bact = 0
    for line in open(sam):
        if line[0] == "@":
            continue
        f = line.split("\t", 6)
        flag, mapq = int(f[1]), int(f[4])
        if flag & 0x904 or mapq < 25:          # unmapped, secondary or supplementary, or MAPQ < 25
            continue
        endo, contig, start, end = truth[f[0]]
        if not endo:
            bact += 1
            continue
        pos = int(f[3]) - 1                     # SAM POS is 1-based
        span = sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", f[5]))
        if f[2] == contig and (abs(pos - start) <= 10 or abs(pos + span - end) <= 10):
            ok += 1
        else:
            wrong += 1
    print("%-8s %16d %16d %16d" % (name, ok, wrong, bact))
EOF
cpu() { awk -F': ' '/User time|System time/ {s += $2} END {printf "%.0f", s}' "$@"; }
wall() { grep Elapsed "$1" | awk '{print $NF}'; }
{
  echo
  echo "CPU seconds (user + system): bwa aln + samse $(cpu time.bwa_aln.txt time.bwa_samse.txt), BreWeRY $(cpu time.brewery.txt)"
  echo "wall clock: bwa aln $(wall time.bwa_aln.txt) + samse $(wall time.bwa_samse.txt), BreWeRY $(wall time.brewery.txt)"
  echo "peak memory (kB): bwa aln $(grep Maximum time.bwa_aln.txt | awk '{print $NF}'), BreWeRY $(grep Maximum time.brewery.txt | awk '{print $NF}')"
  echo
  echo "paper (server, 6 threads): bwa_aln 1,618,026 correct / 340 wrong / 39 bacterial, 45,317 CPU s;"
  echo "                           brewery 1,632,747 correct / 186 wrong / 132 bacterial, 18,914 CPU s (0.42x)"
} >> results.txt
cat results.txt
echo "[$(date '+%F %T')] done: $V/results.txt (timings in $V/time.*.txt)"
