"""Shared provenance and fail-closed call-file helpers for tools/gate scripts."""
import glob
import hashlib
import subprocess
import sys
from pathlib import Path


def ident(script):
    """First output line: the script's sha256 and the repo commit, so every verdict names the code that made it."""
    p = Path(script).resolve()
    sha = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    try:
        git = subprocess.run(["git", "-C", str(p.parent), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        git = "none"
    return f"# {p.name} sha256:{sha} git:{git}"


def pair(sw, a, b, name, script):
    """Both tags' `name` file (calls.vcf / calls.tsv) of a sweep. A sweep with neither is not called (skipped, counted); one
    with only one tag, or a missing, empty or header-less file, stops the check (exit 2): a missing call set must never
    read as "no change"."""
    fa, fb = (glob.glob(f"{sw}/bench/*.{t}.tralala_pack/{name}") for t in (a, b))
    if not fa and not fb:
        return None
    prog = Path(script).name
    for t, f in ((a, fa), (b, fb)):
        if f:
            with open(f[0]) as fh:
                head = fh.readline()
        else:
            head = ""
        if not head or (name.endswith(".vcf") and not head.startswith("##")):
            sys.exit(f"{prog}: missing or empty {name} for tag {t} in {sw}")
    return fa[0], fb[0]


def done(cells, n, script):
    """Stop (exit 2) when no sweep of any cell had both tags called."""
    if n == 0:
        sys.exit(f"{Path(script).name}: no sweep with calls for both tags in {' '.join(cells)}")


def read_calls(vcf, script):
    """A calls VCF's text; a missing file, a 0-byte file or one without a #CHROM header stops the gate (exit 2)."""
    text = vcf.read_text() if vcf.is_file() else ""
    if "\n#CHROM" not in "\n" + text:
        sys.exit(f"{Path(script).name}: missing or empty calls {vcf}")
    return text
