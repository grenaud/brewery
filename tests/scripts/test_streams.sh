#!/usr/bin/env bash
# Single-pass input from non-seekable streams: stdin, pipes, /dev/fd/N, process
# substitution and named pipes, for every input format. Each run must produce
# exactly the records of the same input read from a regular file.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

RAW_BAM=$DATA/rawAncientDNA.200.bam
RAW_SAM=$DATA/rawAncientDNA.200.sam
LEEHOM_BAM=$DATA/leeHom.200.bam
R1=$DATA/rawAncientDNA.100_r1.fq.gz
R2=$DATA/rawAncientDNA.100_r2.fq.gz

aln "$TMP/raw.sam" "$REF" "$RAW_BAM"
aln "$TMP/leehom.sam" "$REF" "$LEEHOM_BAM"
aln "$TMP/fq_pairs.sam" "$REF" "$R1" "$R2"

# BAM
aln "$TMP/s1.sam" "$REF" - < "$RAW_BAM"
compare same-records "$TMP/raw.sam" "$TMP/s1.sam"
cat "$RAW_BAM" | aln "$TMP/s2.sam" "$REF" -
compare same-records "$TMP/raw.sam" "$TMP/s2.sam"
pass "BAM from stdin (redirect and pipe)"

aln "$TMP/s3.sam" "$REF" /dev/fd/3 3< "$RAW_BAM"
compare same-records "$TMP/raw.sam" "$TMP/s3.sam"
aln "$TMP/s4.sam" "$REF" /dev/fd/3 3< <(cat "$RAW_BAM")
compare same-records "$TMP/raw.sam" "$TMP/s4.sam"
aln "$TMP/s5.sam" "$REF" <(cat "$RAW_BAM")
compare same-records "$TMP/raw.sam" "$TMP/s5.sam"
pass "BAM from /dev/fd/N (file and pipe) and process substitution"

mkfifo "$TMP/fifo"
cat "$LEEHOM_BAM" > "$TMP/fifo" &
aln "$TMP/s6.sam" "$REF" "$TMP/fifo"
wait
compare same-records "$TMP/leehom.sam" "$TMP/s6.sam"
pass "BAM from a named pipe"

# SAM, gzip-compressed SAM and CRAM
cat "$RAW_SAM" | aln "$TMP/s7.sam" "$REF" -
compare same-records "$TMP/raw.sam" "$TMP/s7.sam"
gzip -c "$RAW_SAM" | aln "$TMP/s8.sam" "$REF" -
compare same-records "$TMP/raw.sam" "$TMP/s8.sam"
cat "$DATA/leeHom.200.cram" | aln "$TMP/s9.sam" "$REF" -
compare same-records "$TMP/leehom.sam" "$TMP/s9.sam"
pass "SAM, SAM.gz and CRAM from a pipe"

# FASTQ: gzip and plain from stdin, two files with both mates from pipes, interleaved (-p) from stdin
zcat "$R1" > "$TMP/r1.fq"
zcat "$R2" > "$TMP/r2.fq"
aln "$TMP/f1.sam" "$REF" - "$R2" < "$R1"
compare same-records "$TMP/fq_pairs.sam" "$TMP/f1.sam"
aln "$TMP/f2.sam" "$REF" <(cat "$TMP/r1.fq") - < "$TMP/r2.fq"
compare same-records "$TMP/fq_pairs.sam" "$TMP/f2.sam"
aln "$TMP/f3.sam" "$REF" /dev/fd/3 /dev/fd/4 3< <(cat "$R1") 4< <(zcat "$R2")
compare same-records "$TMP/fq_pairs.sam" "$TMP/f3.sam"
pass "two-file FASTQ(.gz) from stdin, /dev/fd/N and process substitution"

paste <(paste - - - - < "$TMP/r1.fq") <(paste - - - - < "$TMP/r2.fq") | tr '\t' '\n' > "$TMP/interleaved.fq"
gzip -c "$TMP/interleaved.fq" | aln "$TMP/f4.sam" -p "$REF" -
compare same-records "$TMP/fq_pairs.sam" "$TMP/f4.sam"
pass "interleaved FASTQ.gz (-p) from a pipe"

cat "$TMP/r1.fq" | aln "$TMP/f5.sam" "$REF" -
compare count "$TMP/f5.sam" 100
[[ $(grep -v '^@' "$TMP/f5.sam" | cut -f2 | sort -u) == 4 ]] || die "single-end FASTQ: flags are not all 4"
pass "single-end FASTQ from a pipe (/1 suffix does not make it paired)"

# Empty stdin: header only, exit status 0.
aln "$TMP/e.sam" "$REF" - < /dev/null
compare count "$TMP/e.sam" 0
compare header "$TMP/e.sam" --sq "$REF_SQ"
pass "empty input"

# Output to a pipe and to /dev/stdout
"$BREWERY" aln --bam "$REF" "$LEEHOM_BAM" 2> /dev/null | "$BREWERY" aln "$REF" - > "$TMP/o1.sam" 2> /dev/null
compare same-records "$TMP/leehom.sam" "$TMP/o1.sam"
aln "$TMP/o2.sam" -f /dev/stdout "$REF" "$LEEHOM_BAM"
compare same-records "$TMP/leehom.sam" "$TMP/o2.sam"
pass "BAM through a pipe into a second brewery; -f /dev/stdout"

finish
