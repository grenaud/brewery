#!/usr/bin/env bash
# brewery_cli_mock.sh -- stand-in for the future `brewery` binary, implemented with bwa 0.7.17,
# to test bench/run_rcrs.sh's ALIGNER=brewery hook (and as a reference for the CLI contract):
#
#   brewery_cli_mock.sh index [-p PREFIX] <ref.fa>
#   brewery_cli_mock.sh aln [-t N] [bwa-aln options] <prefix> <reads.bam|reads.fq[.gz]> [reads_2.fq[.gz]] > out.sam
#
# One step, SAM on stdout.  A BAM input may mix merged reads and adjacent pairs (aligned with
# bwa aln -b -0/-1/-2 + samse/sampe); one FASTQ = single-end; two FASTQs = pairs.
set -euo pipefail
BWA=${BWA:-bwa}
cmd=${1:-}; shift || true
case $cmd in
  index) prefix=; if [ "${1:-}" = -p ]; then prefix=$2; shift 2; fi; exec $BWA index -p "${prefix:-$1}" "$1" ;;
  aln) ;;
  *) echo "usage: $0 index [-p PREFIX] <ref.fa> | aln [opts] <prefix> <reads> [reads_2]" >&2; exit 1 ;;
esac
opts=()
while [ $# -gt 0 ] && [ "${1:0:1}" = "-" ] && [ "$1" != "-" ]; do
  case $1 in
    -t|-n|-o|-e|-i|-d|-l|-k|-m|-M|-O|-E|-R|-q|-B) opts+=("$1" "$2"); shift 2 ;;
    *) opts+=("$1"); shift ;;
  esac
done
ref=$1; r1=$2; r2=${3:-}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/brewery_mock.XXXXXX"); trap 'rm -rf "$tmp"' EXIT
if [ -z "$r2" ] && [ "$(gzip -dc < "$r1" 2>/dev/null | head -c4 || true)" = $'BAM\1' ]; then
  $BWA aln "${opts[@]}" -b -0 "$ref" "$r1" > "$tmp/0.sai" 2>/dev/null
  $BWA samse "$ref" "$tmp/0.sai" "$r1" 2>/dev/null
  if [ "$(samtools view -c -f 0x41 "$r1")" -gt 0 ]; then
    $BWA aln "${opts[@]}" -b -1 "$ref" "$r1" > "$tmp/1.sai" 2>/dev/null
    $BWA aln "${opts[@]}" -b -2 "$ref" "$r1" > "$tmp/2.sai" 2>/dev/null
    $BWA sampe "$ref" "$tmp/1.sai" "$tmp/2.sai" "$r1" "$r1" 2>/dev/null | grep -v '^@'
  fi
elif [ -z "$r2" ]; then
  $BWA aln "${opts[@]}" "$ref" "$r1" > "$tmp/0.sai" 2>/dev/null
  $BWA samse "$ref" "$tmp/0.sai" "$r1" 2>/dev/null
else
  $BWA aln "${opts[@]}" "$ref" "$r1" > "$tmp/1.sai" 2>/dev/null
  $BWA aln "${opts[@]}" "$ref" "$r2" > "$tmp/2.sai" 2>/dev/null
  $BWA sampe "$ref" "$tmp/1.sai" "$tmp/2.sai" "$r1" "$r2" 2>/dev/null
fi
