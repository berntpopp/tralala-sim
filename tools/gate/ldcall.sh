#!/usr/bin/env bash
# ldcall: catalogue-mode calls of one ld250 config (Slurm array index = jobs.txt line; or IDX=<line>), wgs XX.
#   env X=<cell dir> CALLER=<tralala caller binary> REF=<hg38.fa> TAG=<tag>; writes
#   X/runs/<arm>/<config>/bench/L0.cat.<TAG>.tralala_pack/calls.{vcf,tsv} via a temp dir and mv (atomic), and stops on a
#   missing BAM or an empty VCF.
set -euo pipefail
X=${X:?cell dir} CALLER=${CALLER:?caller binary} REF=${REF:?reference fasta} TAG=${TAG:?call tag}
i=${IDX:-${SLURM_ARRAY_TASK_ID:?array index or IDX}}
cfg=$(sed -n "${i}p" "$X/jobs.txt" | cut -f1)
[[ -n $cfg ]] || { echo "ldcall: no line $i in $X/jobs.txt" >&2; exit 1; }
name=$(basename "$cfg" .toml) arm=$(basename "$(dirname "$cfg")")
r=$X/runs/$arm/$name
shopt -s nullglob; bams=("$r"/reads/*.bam); shopt -u nullglob
((${#bams[@]} == 1)) || { echo "ldcall: want one BAM in $r/reads, found ${#bams[@]}" >&2; exit 1; }
o=$r/bench/L0.cat.$TAG.tralala_pack t=$r/bench/.L0.cat.$TAG.tmp.$$
rm -rf "${t:?}"; mkdir -p "$t"
nice "$CALLER" call -r "${bams[0]}" -f "$REF" -c "$X/catalog.trgt.bed" --catalog-format trgt --sex XX --assay wgs -t 4 \
  -o "$t/calls.vcf" --tsv "$t/calls.tsv"
grep -q '^#CHROM' "$t/calls.vcf" || { echo "ldcall: empty VCF for $name" >&2; rm -rf "${t:?}"; exit 1; }
rm -rf "${o:?}"; mv "$t" "$o"
