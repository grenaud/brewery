#!/usr/bin/env bash
# Command-line and input errors: exit status 1 and a clear message, never a crash.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

RAW_BAM=$DATA/rawAncientDNA.200.bam

expect_failure "Usage: +brewery <command>" "$BREWERY"
expect_failure "unknown command 'frobnicate'" "$BREWERY" frobnicate
expect_failure "Usage: brewery aln" "$BREWERY" aln
expect_failure "missing arguments" "$BREWERY" aln "$REF"
expect_failure "unknown option" "$BREWERY" aln -Z "$REF" "$RAW_BAM"
expect_failure "invalid value 'x' for -o" "$BREWERY" aln -o x "$REF" "$RAW_BAM"
expect_failure "--damage" "$BREWERY" aln --damage 2 "$REF" "$RAW_BAM"
# The estimate is the default; asking for it explicitly with a fixed-model option or --bwa-compat is an error.
expect_failure "estimates --damage-decay and --damage-floor" "$BREWERY" aln --damage auto --damage-floor 0.01 "$REF" "$RAW_BAM"
expect_failure "cannot be combined with --bwa-compat" "$BREWERY" aln --bwa-compat --damage auto "$REF" "$RAW_BAM"
expect_failure "requires an argument" "$BREWERY" aln "$REF" "$RAW_BAM" -t
expect_failure "only one input can be read from standard input" "$BREWERY" aln "$REF" - -
pass "usage errors"

expect_failure "cannot open 'missing.bam'" "$BREWERY" aln "$REF" missing.bam
expect_failure "cannot find the index '$TMP/noref'" "$BREWERY" aln "$TMP/noref" "$RAW_BAM"
printf '\x01\x02\x03\x04binary garbage\x00\xff' > "$TMP/garbage.bin"
expect_failure "unsupported input format" "$BREWERY" aln "$REF" "$TMP/garbage.bin"
if command -v bzip2 > /dev/null; then
    bzip2 -c "$DATA/rawAncientDNA.200.sam" > "$TMP/in.sam.bz2"
    expect_failure "only uncompressed, gzip and BGZF input" "$BREWERY" aln "$REF" "$TMP/in.sam.bz2"
fi
expect_failure "only accepted for paired FASTQ" "$BREWERY" aln "$REF" "$RAW_BAM" "$DATA/rawAncientDNA.100_r2.fq.gz"
pass "unreadable inputs and index"

head -c 10000 "$RAW_BAM" > "$TMP/trunc.bam"
expect_failure "truncated or corrupt BAM record" "$BREWERY" aln "$REF" "$TMP/trunc.bam"
printf '@a\nACGT\n+\nII\n' > "$TMP/trunc.fq"
expect_failure "malformed FASTQ" "$BREWERY" aln "$REF" "$TMP/trunc.fq"
zcat "$DATA/rawAncientDNA.100_r2.fq.gz" | head -n 396 > "$TMP/short_r2.fq"
expect_failure "different numbers of reads" "$BREWERY" aln "$REF" "$DATA/rawAncientDNA.100_r1.fq.gz" "$TMP/short_r2.fq"
zcat "$DATA/rawAncientDNA.100_r2.fq.gz" | sed '1s/.*/@other\/2/' > "$TMP/renamed_r2.fq"
expect_failure "read names differ" "$BREWERY" aln "$REF" "$DATA/rawAncientDNA.100_r1.fq.gz" "$TMP/renamed_r2.fq"
pass "truncated and inconsistent inputs"

expect_failure "cannot open output" "$BREWERY" aln -f "$TMP/no/such/dir/out.sam" "$REF" "$RAW_BAM"
pass "unwritable output"

# Lone mates are aligned as single reads with a warning, never an error.
printf 'a\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\nb\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n' > "$TMP/lone.sam"
aln "$TMP/lone_out.sam" "$REF" "$TMP/lone.sam"
grep -q "aligning it as a single read" "$TMP/stderr" || die "no lone-mate warning"
compare count "$TMP/lone_out.sam" 2
pass "lone mate: warning, exit status 0"

finish
