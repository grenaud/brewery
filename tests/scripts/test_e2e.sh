#!/usr/bin/env bash
# End-to-end `brewery aln` runs on real data. The reference is tiny_ref.fa (random sequence), so
# every read is unmapped and the records must pass through exactly as compare_sam.py expects.
#   rawAncientDNA.200.*  first 200 records of leeHom's testData/rawAncientDNA.bam
#                        (MPI raw BAM: no header, 100 adjacent R1/R2 pairs, XI/YI/XJ/YJ tags)
#   leeHom.200.*         leeHom --ancientdna output for those reads (50 merged + 50 pairs,
#                        FF tags, one QC-failed pair, @PG ID:leeHom)
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

RAW_BAM=$DATA/rawAncientDNA.200.bam
RAW_SAM=$DATA/rawAncientDNA.200.sam
LEEHOM_BAM=$DATA/leeHom.200.bam
LEEHOM_SAM=$DATA/leeHom.200.sam

# 1. Raw paired BAM with an empty header: count, order, pairing flags, tag passthrough.
aln "$TMP/raw.sam" "$REF" "$RAW_BAM"
compare passthrough "$RAW_SAM" "$TMP/raw.sam" --expect 200 --tags XI,YI,XJ,YJ
compare header "$TMP/raw.sam" --sq "$REF_SQ" --input "$RAW_SAM" --cl "aln $REF $RAW_BAM"
grep -q "read 200 input records: 100 units = 0 single + 0 merged + 100 pairs" "$TMP/stderr" \
    || die "unexpected input summary: $(cat "$TMP/stderr")"
pass "raw BAM: 200 records in order, XI/YI/XJ/YJ preserved, header"

# 2. The same reads as SAM text.
aln "$TMP/raw_from_sam.sam" "$REF" "$RAW_SAM"
compare same-records "$TMP/raw.sam" "$TMP/raw_from_sam.sam"
pass "SAM input gives the same records as BAM input"

# 3. leeHom output: merged reads and pairs mixed in one BAM; FF and QC-fail flags kept; @PG chained.
aln "$TMP/leehom.sam" "$REF" "$LEEHOM_BAM"
compare passthrough "$LEEHOM_SAM" "$TMP/leehom.sam" --expect 150 --tags FF,XI,YI
compare header "$TMP/leehom.sam" --sq "$REF_SQ" --pp leeHom --input "$LEEHOM_SAM"
grep -q "100 units = 0 single + 50 merged + 50 pairs" "$TMP/stderr" || die "leeHom summary: $(cat "$TMP/stderr")"
[[ $(awk '!/^@/ && int($2 / 512) % 2 == 1' "$TMP/leehom.sam" | wc -l) -eq 2 ]] || die "QC-fail flags not preserved"
pass "leeHom BAM: 50 merged + 50 pairs, FF tags, QC-fail flag, @PG PP:leeHom"

# 4. BAM output to a file and to stdout; reading it back gives the same records.
aln "$TMP/unused" -f "$TMP/out.bam" "$REF" "$LEEHOM_BAM"
[[ ! -s "$TMP/unused" ]] || die "-f FILE also wrote to stdout"
[[ $(head -c 2 "$TMP/out.bam" | od -An -tx1 | tr -d ' ') == 1f8b ]] || die "out.bam is not BGZF"
aln "$TMP/rt.sam" "$REF" "$TMP/out.bam"
compare same-records "$TMP/leehom.sam" "$TMP/rt.sam"
[[ $(grep -c '^@PG' "$TMP/rt.sam") -eq 3 ]] || die "round trip: expected 3 @PG lines"
grep -q $'^@PG\tID:brewery\.1\tPP:brewery\t' "$TMP/rt.sam" || die "round trip: second @PG not chained"
aln "$TMP/stdout.bam" --bam -t 3 "$REF" "$LEEHOM_BAM"
aln "$TMP/rt2.sam" "$REF" "$TMP/stdout.bam"
compare same-records "$TMP/leehom.sam" "$TMP/rt2.sam"
aln "$TMP/u.bam" --ubam "$REF" "$LEEHOM_BAM"
aln "$TMP/rt3.sam" "$REF" "$TMP/u.bam"
compare same-records "$TMP/leehom.sam" "$TMP/rt3.sam"
pass "BAM / uncompressed BAM output (file, stdout, threads) round-trips"

# 5. Paired FASTQ.gz files hold the same reads as the raw BAM (no aux tags in FASTQ).
aln "$TMP/fq.sam" "$REF" "$DATA/rawAncientDNA.100_r1.fq.gz" "$DATA/rawAncientDNA.100_r2.fq.gz"
compare same-records "$TMP/raw.sam" "$TMP/fq.sam" --core
compare header "$TMP/fq.sam" --sq "$REF_SQ"
pass "two-file FASTQ.gz gives the same records as the BAM"

# 6. Batching does not change order or content.
aln "$TMP/batch.sam" --batch-size 7 "$REF" "$LEEHOM_BAM"
compare same-records "$TMP/leehom.sam" "$TMP/batch.sam"
pass "--batch-size 7 keeps the input order"

# 7. Read group: -r adds @RG and RG:Z to every record.
aln "$TMP/rg.sam" -r '@RG\tID:lib1\tSM:Ust_Ishim' "$REF" "$RAW_BAM"
grep -q $'^@RG\tID:lib1\tSM:Ust_Ishim$' "$TMP/rg.sam" || die "@RG line missing"
[[ $(grep -v '^@' "$TMP/rg.sam" | grep -c $'\tRG:Z:lib1') -eq 200 ]] || die "RG:Z missing on some records"
pass "-r read group"

# 8. Other subcommands.
"$BREWERY" version > "$TMP/version.txt"
grep -q '^brewery [0-9]' "$TMP/version.txt" || die "brewery version"
"$BREWERY" index -v 1 -p "$TMP/tiny" "$REF_FASTA" || die "brewery index"
for ext in pac ann amb rybwt rysa; do [[ -s "$TMP/tiny.$ext" ]] || die "brewery index wrote no .$ext"; done
"$BREWERY" aln -h > "$TMP/help.txt"
grep -q -- "-n 0.01 -o 2 -l 16500" "$TMP/help.txt" || die "aln -h"
pass "version / index / aln -h"

finish
