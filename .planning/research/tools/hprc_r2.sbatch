#!/bin/bash
# Decode pack repeat arrays from HPRC release 2 assemblies (see 07-decisions/hprc/README.md).
# Array job: task i handles manifest rows [i*CHUNK, (i+1)*CHUNK). Per-haplotype output stays on scratch.
#   sbatch --array=0-15%4 hprc_r2.sbatch          # %4: at most 4 tasks hit S3 at once
#SBATCH -p short
#SBATCH --exclude=hpc-cpu-43
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 4:00:00
#SBATCH -J hprc-r2
set -euo pipefail
W=/data/cephfs-1/work/groups/scholl/users/poppb_c/tralala-bench
SC=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/hprc_r2
CHUNK=30
LOCI="ADTKD_MUC1 FXS_FMR1 SCA1_ATXN1 SCA2_ATXN2 EPM1_CSTB RCPS_EIF4A3 CJD_PRNP SCA27B_FGF14"
export PATH=$W/env/bin:$PATH
i=$SLURM_ARRAY_TASK_ID
mkdir -p "$SC/run" "$SC/cache"
packs=(); for l in $LOCI; do packs+=("$W/wt-hprc/packs/$l/pack.json"); done
python3 -I "$W/wt-hprc/.planning/research/tools/hprc_loci.py" extract --manifest "$SC/manifest.tsv" \
  --rows "$((i * CHUNK)):$(((i + 1) * CHUNK))" --cache "$SC/cache" --ref "$W/ref/hg38.fa" \
  --rate 2M --out "$SC/run/part$i.jsonl" "${packs[@]}"
