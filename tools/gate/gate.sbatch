#!/usr/bin/env bash
# Fail-closed real-WGS paired gate job (BASE_BIN vs CAND_BIN on a split-filtered catalog).
# Required env: BASE_BIN, CAND_BIN, BASE_SHA, CAND_SHA, OUT, REF, BAM, CATALOG.
# Optional env: CATALOG_FORMAT (trgt), SEX (XY), SPLIT (train|holdout), WGSDIFF, AUDIT_LOG, CPUS, EXTRA_ARGS.
# Exit codes: 0 = identical, 1 = changed, 2 = invalid/guard refusal/caller failure.
#SBATCH -J trl-gate
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 2:00:00
set -euo pipefail

die() { echo "gate.sbatch: $*" >&2; exit 2; }

for var in BASE_BIN CAND_BIN BASE_SHA CAND_SHA OUT REF BAM CATALOG; do
    [[ -n "${!var:-}" ]] || die "missing required env var: ${var}"
done

SPLIT="${SPLIT:-train}"
CATALOG_FORMAT="${CATALOG_FORMAT:-trgt}"
SEX="${SEX:-XY}"
CPUS="${CPUS:-${SLURM_CPUS_PER_TASK:-16}}"
WGSDIFF="${WGSDIFF:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/wgsdiff.py}"

[[ ! -e "${OUT}" ]] || die "refusing existing OUT=${OUT}"
[[ -x "${BASE_BIN}" ]] || die "BASE_BIN not executable: ${BASE_BIN}"
[[ -x "${CAND_BIN}" ]] || die "CAND_BIN not executable: ${CAND_BIN}"
[[ -r "${REF}" ]] || die "REF not readable: ${REF}"
[[ -r "${BAM}" ]] || die "BAM/CRAM not readable: ${BAM}"
[[ -r "${CATALOG}" ]] || die "CATALOG not readable: ${CATALOG}"
[[ -r "${WGSDIFF}" ]] || die "WGSDIFF not readable: ${WGSDIFF}"

case "${SPLIT}" in
    train)
        CHRM_RE='^(chr)?([1-9]|1[0-8])\t'
        ;;
    holdout)
        if [[ "${UNLOCK_TIER_C_RELEASE_SCORE:-0}" != "1" ]]; then
            die "SPLIT=holdout is locked; set UNLOCK_TIER_C_RELEASE_SCORE=1 for pre-release aggregate scoring only"
        fi
        CHRM_RE='^(chr)?(19|20|21|22|X)\t'
        ;;
    *)
        die "unknown SPLIT=${SPLIT} (expected train or holdout)"
        ;;
esac

base_hash="$(sha256sum "${BASE_BIN}" | awk '{print $1}')"
cand_hash="$(sha256sum "${CAND_BIN}" | awk '{print $1}')"
if [[ "${BASE_SHA}" != "${CAND_SHA}" && "${base_hash}" == "${cand_hash}" ]]; then
    die "distinct SHAs (${BASE_SHA} vs ${CAND_SHA}) yielded identical binary hash ${base_hash}"
fi

mkdir -p "${OUT}/base" "${OUT}/cand"
split_cat="${OUT}/catalog.${SPLIT}.bed"
awk -v re="${CHRM_RE}" '/^#/ || $0 ~ re' "${CATALOG}" > "${split_cat}"
split_loci="$(grep -cv '^#' "${split_cat}" || true)"
(( split_loci > 0 )) || die "split=${SPLIT} produced 0 loci from ${CATALOG}"

base_ver="$("${BASE_BIN}" --version 2>&1 || true)"
cand_ver="$("${CAND_BIN}" --version 2>&1 || true)"
{
    echo "split=${SPLIT}"
    echo "base_sha=${BASE_SHA} base_hash=${base_hash} base_ver=${base_ver}"
    echo "cand_sha=${CAND_SHA} cand_hash=${cand_hash} cand_ver=${cand_ver}"
    echo "bam=${BAM}"
    echo "catalog=${CATALOG} split_loci=${split_loci}"
} | tee "${OUT}/provenance.txt"

run_one() {
    local label="$1" bin="$2" dir="${OUT}/$1" t0="${SECONDS}" rc=0
    local -a extra_args=()
    if [[ -n "${EXTRA_ARGS:-}" ]]; then
        read -r -a extra_args <<< "${EXTRA_ARGS}"
    fi
    "${bin}" call -r "${BAM}" -f "${REF}" -c "${split_cat}" --catalog-format "${CATALOG_FORMAT}" \
        --sex "${SEX}" -t "${CPUS}" -o "${dir}/calls.vcf" --tsv "${dir}/calls.tsv" \
        ${extra_args[@]+"${extra_args[@]}"} 2> "${dir}/stderr.log" || rc=$?
    echo "${label} rc=${rc} wall=$((SECONDS - t0))s"
    if (( rc != 0 )) || ! grep -q '^#CHROM' "${dir}/calls.vcf" 2>/dev/null; then
        tail -n 5 "${dir}/stderr.log" >&2 || true
        die "${label} caller failed or produced empty VCF (rc=${rc})"
    fi
}

run_one base "${BASE_BIN}"
run_one cand "${CAND_BIN}"

set +e
diff_out="$(python3 -I "${WGSDIFF}" "${OUT}/base/calls.vcf" "${OUT}/cand/calls.vcf")"
diff_rc=$?
set -e
printf '%s\n' "${diff_out}" | tee "${OUT}/wgsdiff.txt"
printf '%d\n' "${diff_rc}" > "${OUT}/exit_code"

if [[ "${SPLIT}" == "holdout" ]]; then
    audit_log="${AUDIT_LOG:-$(dirname "${OUT}")/holdout_audit.log}"
    mkdir -p "$(dirname "${audit_log}")"
    verdict="$(printf '%s\n' "${diff_out}" | tail -n 1)"
    printf '%s\tsplit=%s\tbase=%s\tcand=%s\tout=%s\trc=%d\t%s\n' \
        "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${SPLIT}" "${BASE_SHA}" "${CAND_SHA}" "${OUT}" "${diff_rc}" "${verdict}" \
        >> "${audit_log}"
fi

exit "${diff_rc}"
