#!/usr/bin/env bash
# Train a ReSeq2 profile (P.reseq + P.reseq.ipf) on a real paired-end BAM, for `bench.py config
# --reads short-reseq --reseq-profile P.reseq`. Needs samtools and reseq2 (2.0.3) on PATH.
#   tools/train-reseq-profile.sh BAM REF.fa OUT_DIR NAME [CONTIG...]   (default contigs: chr19-chr22)
# HG002 NovaSeq PCR-free 30x, chr19-chr22 (51.5 M reads), 16 threads: ~2.9 h, mostly the bias fits.
# The profile is learned from a real sample's reads: keep it next to the data, never commit it.
# ponytail: four contigs (GC 0.45-0.65 and >= 0.65 depth still off vs real, docs/benchmark.md); upgrade: more contigs.
set -euo pipefail
[ $# -ge 4 ] || { echo "usage: $0 BAM REF.fa OUT_DIR NAME [CONTIG...]" >&2; exit 2; }
bam=$(realpath "$1") ref=$(realpath "$2") out=$3 name=$4; shift 4
contigs=("$@"); [ $# -gt 0 ] || contigs=(chr19 chr20 chr21 chr22)
threads=${THREADS:-16}
for t in samtools reseq2; do command -v "$t" >/dev/null || { echo "$t not on PATH" >&2; exit 1; }; done
mkdir -p "$out" && cd "$out"
# ReSeq2 needs a reference with exactly the BAM's contigs and both mates on them: keep the chosen
# contigs' @SQ lines and pairs whose mate is on the same contig (RNEXT "=").
want=$(printf 'SN:%s\n' "${contigs[@]}")
[ -s sub.bam.bai ] || {
  samtools view -h "$bam" "${contigs[@]}" |
    awk -F'\t' -v want="$want" 'BEGIN{OFS="\t"; n=split(want, w, "\n"); for (i = 1; i <= n; i++) keep[w[i]] = 1}
      /^@SQ/{if ($2 in keep) print; next} /^@/{print; next} $7 == "="{print}' |
    samtools view -@ "$threads" -b -o sub.bam -
  samtools index sub.bam
}
[ -s ref.fa ] || samtools faidx "$ref" "${contigs[@]}" > ref.fa
reseq2 illuminaPE -j "$threads" -r ref.fa -b sub.bam --statsOnly -S "$name.reseq"
# fits the .ipf next to the profile once, so parallel simulations never race to write it
reseq2 illuminaPE -j "$threads" -r ref.fa -s "$name.reseq" --stopAfterEstimation
reseq2 queryProfile -s "$name.reseq" --maxReadLength
