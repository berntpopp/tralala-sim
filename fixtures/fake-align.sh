#!/bin/sh
# Fake aligner for tests and CI (POSIX sh + awk). Not an aligner: a read maps where it occurs
# exactly (forward, else reverse complement) in the reference FASTA, else it is unmapped.
#   fake-align.sh --version
#   fake-align.sh index REF.fa               # writes empty REF.fa.{amb,ann,bwt,pac,sa}
#   fake-align.sh align REF.fa RG OUT.sam R1.fq [R2.fq] [--fail] [--empty]
#   fake-align.sh sort IN.sam OUT            # copies IN to OUT and writes OUT.bai (not a BAM)
# align writes @SQ per record, the @RG line (literal \t = tab), a @PG line, and per mapped read
# an SA:Z and XA:Z tag naming its own hit, so tests can check that tralala lifts them.
set -eu
case "${1:-}" in
  --version) echo "fake-align 1.0"; exit 0 ;;
  index) for e in amb ann bwt pac sa; do : > "$2.$e"; done; exit 0 ;;
  sort) cp "$2" "$3"; : > "$3.bai"; exit 0 ;;
  align) ;;
  *) echo "fake-align: unknown command ${1:-}" >&2; exit 2 ;;
esac
ref=$2 rg=$3 out=$4 r1=$5 r2='' empty=''
shift 5
for a in "$@"; do
  case "$a" in
    --fail) echo "fake-align: failing on request" >&2; exit 3 ;;
    --empty) empty=1 ;;
    *) r2=$a ;;
  esac
done
awk -v rg="$rg" -v r2="$r2" -v cl="fake-align align $ref $out" '
  function rc(s,   t, i, c) {
    t = ""
    for (i = length(s); i >= 1; i--) {
      c = substr(s, i, 1)
      t = t (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : c == "T" ? "A" : "N")
    }
    return t
  }
  function rev(s,   t, i) { t = ""; for (i = length(s); i >= 1; i--) t = t substr(s, i, 1); return t }
  # Sets hit_name, hit_pos (1-based) and hit_rev; returns 1 when the read occurs exactly.
  function place(s,   k, p) {
    for (k = 1; k <= n; k++) {
      p = index(seq[k], s); if (p) { hit_name = name[k]; hit_pos = p; hit_rev = 0; return 1 }
      p = index(seq[k], rc(s)); if (p) { hit_name = name[k]; hit_pos = p; hit_rev = 1; return 1 }
    }
    return 0
  }
  FNR == NR {
    if (/^>/) { n++; split(substr($0, 2), f, /[ \t]/); name[n] = f[1]; next }
    seq[n] = seq[n] $0; next
  }
  function header(   k) {
    for (k = 1; k <= n; k++) printf "@SQ\tSN:%s\tLN:%d\n", name[k], length(seq[k])
    gsub(/\\t/, "\t", rg); print rg
    printf "@PG\tID:fake-align\tPN:fake-align\tCL:%s\n", cl
    done = 1
  }
  FNR == 1 { header() }
  END { if (!done) header() }
  {
    q1 = substr($0, 2); sub(/[ \t].*/, "", q1); getline s1; getline; getline u1
    paired = (r2 != "")
    if (paired) { getline l < r2; getline s2 < r2; getline l < r2; getline u2 < r2 }
    m1 = place(s1); n1 = hit_name; p1 = hit_pos; v1 = hit_rev
    if (paired) { m2 = place(s2); n2 = hit_name; p2 = hit_pos; v2 = hit_rev }
    emit(q1, s1, u1, m1, n1, p1, v1, paired, m2, n2, p2, v2, 64)
    if (paired) emit(q1, s2, u2, m2, n2, p2, v2, 1, m1, n1, p1, v1, 128)
  }
  function emit(q, s, u, m, nm, p, v, paired, mm, mn, mp, mv, which,   flag, rn, pn, tags) {
    flag = paired ? 1 + which : 0
    if (!m) flag += 4
    if (paired && !mm) flag += 8
    if (m && v) flag += 16
    if (paired && mm && mv) flag += 32
    rn = "*"; pn = 0
    if (paired && mm) { rn = (m && mn == nm) ? "=" : mn; pn = mp }
    if (m) {
      if (v) { s = rc(s); u = rev(u) }
      tags = sprintf("\tSA:Z:%s,%d,%s,%dM,60,0;\tXA:Z:%s,%s%d,%dM,0;", nm, p, v ? "-" : "+",
        length(s), nm, v ? "-" : "+", p, length(s))
      printf "%s\t%d\t%s\t%d\t60\t%dM\t%s\t%d\t0\t%s\t%s%s\n", q, flag, nm, p, length(s), rn, pn, s, u, tags
    } else {
      printf "%s\t%d\t*\t0\t0\t*\t%s\t%d\t0\t%s\t%s\n", q, flag, rn, pn, s, u
    }
  }' "$ref" "$r1" > "$out"
# --empty: a SAM with headers only, as when an aligner loses its output
if [ -n "${empty:-}" ]; then grep '^@' "$out" > "$out.h"; mv "$out.h" "$out"; fi
