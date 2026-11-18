# Test data

All files are small and checked in. The real reads come from leeHom's `testData/rawAncientDNA.bam`. That
file is an MPI raw unaligned BAM of Altai Neandertal reads: 95 bp, adapters still present, an empty header,
adjacent R1/R2 records with flags 77/141, and XI/YI/XJ/YJ index tags.

| file | content | made with (samtools 1.10) |
|---|---|---|
| `rawAncientDNA.200.bam` | first 200 records (100 pairs), empty header | `samtools view -h --no-PG rawAncientDNA.bam \| head -n 200 \| samtools view -b --no-PG -o rawAncientDNA.200.bam -` |
| `rawAncientDNA.200.sam` | the same records as SAM | `samtools view -h --no-PG rawAncientDNA.200.bam > rawAncientDNA.200.sam` |
| `rawAncientDNA.100_r{1,2}.fq.gz` | the same reads as two FASTQ files, names ending in /1 and /2 | `samtools fastq -N -1 rawAncientDNA.100_r1.fq.gz -2 rawAncientDNA.100_r2.fq.gz -0 /dev/null -s /dev/null rawAncientDNA.200.bam` |
| `leeHom.200.bam` | leeHom output for those reads: 50 merged (flag 4, FF:i:2/3) + 50 pairs, including one QC-failed pair; @PG ID:leeHom | `leeHom --ancientdna --seed 42 -o leeHom.200.bam rawAncientDNA.200.bam` (see its @PG line) |
| `leeHom.200.sam` | the same as SAM, with its header | `samtools view -h --no-PG -o leeHom.200.sam leeHom.200.bam` |
| `leeHom.200.cram` | the same as CRAM (unaligned, so no reference is needed) | `samtools view -C --no-PG -o leeHom.200.cram leeHom.200.bam` |
| `tiny_ref.fa` | synthetic 2-contig reference (contig1 300 bp, contig2 150 bp) for the command-line tests: random sequence, so no read aligns and every record passes through unmapped | random sequence |
| `rCRS.fa` | the revised Cambridge Reference Sequence (NC_012920.1, 16,569 bp, one N at 3107), contig named `chrM`; index and engine tests | copy of `data/ref/rCRS/rCRS.fa` (`bench/rcrs/prepare_sources.sh`) |
| `rcrs_reads.fq.gz` | 160 reads for `cli.align`: 130 gargammel/leeHom reads (endogenous, NuMT and bacterial; names prefixed `dh.` vi_dhigh, `ex.` vi_extreme, `ss.` perfect_vi_ssextreme) picked by class (bwa-gapped, MAPQ 25, damage rescues, junction, both strands, unmapped) and 30 synthetic `syn.` reads cut from `rCRS.fa` (1-3 bp deletions and insertions, read Ns, reads over the reference N) | `python3 -I tools/validate/make_e2e_fixture.py` (seed 7) |
| `rcrs_reads.oracle_default.tsv.gz` | the exact oracle's answer for those reads, default (damage) mode at the default RY budget (`ry_err=0.005` in its `#params`; regenerated 2026-11-09 for Step 1) | same script: `tools/oracle/oracle --window --junctions -n 0.01 -o 2 -l 16500 rCRS.fa rcrs_reads.fq` |
| `rcrs_reads.oracle_compat.tsv.gz` | the same with `--bwa-compat` | same script |
| `rcrs_reads.bwa.sam.gz` | bwa 0.7.17 `aln -n 0.01 -o 2 -l 16500` + `samse` on those reads | same script (bwa run in a temporary directory with relative names) |
| `rcrs_pairs_r1.fq.gz`, `rcrs_pairs_r2.fq.gz` | 122 pairs for `cli.align`: 2x50 bp rCRS pairs simulated by `bench/sim_adna.py` (60-400 bp molecules, 20% *C. coli*, moderate (`hi.`) and extreme (`ex.`) damage) picked by bwa sampe class (proper, mate-rescued XT:A:M, singleton, unmapped, discordant), plus 30 synthetic `syn.` pairs cut from `rCRS.fa` (chimeras, FF/RF orientations, far inserts, mate 2 with five transversions, mate 2 with Ns) | `python3 -I tools/validate/make_pe_fixture.py` (seed 11) |
| `rcrs_raw_r1.fq.gz`, `rcrs_raw_r2.fq.gz` | 500 raw 2x75 bp pairs for the README quick start (leeHom, then BreWeRY): 450 damaged rCRS molecules (25-200 bp, so most reads run into leeHom's default Illumina adapters; about one in ten too long to merge) and 50 random-sequence molecules (`rawX`, unmapped), 0.3% sequencing errors | `python3 -I tools/validate/make_raw_pairs_fixture.py` (seed 5) |
| `rcrs_pairs.bwa.sam.gz` | bwa 0.7.17 `aln -n 0.01 -o 2 -l 16500` + `sampe` on those pairs (its insert-size model comes from these pairs alone) | same script (bwa run in a temporary directory with relative names) |

Do not regenerate the FASTQ files from leeHom's `rawAncientDNA.f1/f2.gz`. In 20 of these 100 reads, the
first quality character there differs from the BAM. The tests compare BAM input with FASTQ input record by
record, so the FASTQ files must be derived from the BAM.
