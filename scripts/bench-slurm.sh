#!/usr/bin/env bash
# Submit the benchmark as a SLURM array: one task per pack (config -> simulate -> ExpansionHunter -> TSV).
#   scripts/bench-slurm.sh WORK FASTA BUILD PACK_JSON...
# Memory: genome-mode bwa holds the whole hg38 index (~5.5 GB, MaxRSS ~10 GB), hence 16G.
# Needs tralala-sim, ExpansionHunter, bwa and samtools on PATH at submit time (sbatch exports the environment).
# Env: BENCH_ALIGN (genome|region, default genome: <fasta>.bwt etc. must exist), BENCH_SBATCH (extra
# sbatch flags, e.g. "-p short"), BENCH_PARALLEL (tasks at once, default 20), BENCH_CONFIG (extra `bench.py
# config` flags, e.g. "--reads short-reseq --reseq-profile P.reseq --snps-per-kb 1"). When all tasks are done:
#   python3 -I tools/bench.py summary WORK/*/calls.tsv > WORK/summary.tsv
# ponytail: no dependency job for the summary; upgrade: sbatch --dependency=afterok:<array id>.
set -euo pipefail
[ $# -ge 4 ] || { echo "usage: $0 WORK FASTA BUILD PACK_JSON..." >&2; exit 2; }
# realpath -s: a symlinked FASTA keeps its own name, so bwa finds the index files linked next to it
work=$(realpath -m "$1") fasta=$(realpath -s "$2") build=$3; shift 3
root=$(cd "$(dirname "$0")/.." && pwd)
for t in tralala-sim ExpansionHunter bwa samtools; do command -v "$t" >/dev/null || { echo "$t not on PATH" >&2; exit 1; }; done
mkdir -p "$work/logs"
realpath "$@" > "$work/packs.txt"
n=$(wc -l < "$work/packs.txt")
# shellcheck disable=SC2086 # BENCH_SBATCH is a list of flags
sbatch --parsable --array="1-$n%${BENCH_PARALLEL:-20}" -c 4 --mem 16G -t 4:00:00 -J tralala-bench -o "$work/logs/%A_%a.log" \
  ${BENCH_SBATCH:-} --export=ALL,ROOT="$root",WORK="$work",FASTA="$fasta",BUILD="$build",ALIGN="${BENCH_ALIGN:-genome}",CONFIG="${BENCH_CONFIG:-}" \
  <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
pack=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$WORK/packs.txt")
d="$WORK/$(basename "$(dirname "$pack")")"
python3 -I "$ROOT/tools/bench.py" config "$pack" --build "$BUILD" --fasta "$FASTA" --align "$ALIGN" --out "$d/run.toml" $CONFIG
# config --reseq-profile writes a run-local adapters copy
adapters="$ROOT/adapters"; [ -d "$d/adapters" ] && adapters="$d/adapters"
tralala-sim simulate "$d/run.toml" --adapters "$adapters" --force
python3 -I "$ROOT/tools/bench.py" call "$d/out" --reference "$FASTA" --tsv "$d/calls.tsv"
EOF
