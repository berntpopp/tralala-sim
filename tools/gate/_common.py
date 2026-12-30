"""Shared provenance and fail-closed call-file helpers for tools/gate scripts."""
import glob
import hashlib
import subprocess
import sys
from pathlib import Path


def die(msg):
    """Print an invalid-input error to stderr and stop the gate with exit code 2."""
    print(msg, file=sys.stderr)
    sys.exit(2)


def ident(script):
    """First output line: entry script + _common.py sha256 and repo commit, so every verdict names the code that made it."""
    p = Path(script).resolve()
    c = Path(__file__).resolve()
    sha = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    csha = hashlib.sha256(c.read_bytes()).hexdigest()[:12]
    try:
        git = subprocess.run(["git", "-C", str(p.parent), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                             check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        git = "none"
    return f"# {p.name} sha256:{sha} common:{csha} git:{git}"


def pair(sw, a, b, name, script):
    """Both tags' `name` file (calls.vcf / calls.tsv) of a sweep. A sweep with neither is not called (skipped, counted); one
    with only one tag, or a missing, empty or header-less file, stops the check (exit 2): a missing call set must never
    read as "no change"."""
    fa, fb = (glob.glob(f"{sw}/bench/*.{t}.tralala_pack/{name}") for t in (a, b))
    if not fa and not fb:
        return None
    prog = Path(script).name
    for t, f in ((a, fa), (b, fb)):
        text = Path(f[0]).read_text() if f and Path(f[0]).is_file() else ""
        head = text.splitlines()[0] if text else ""
        bad_vcf = name.endswith(".vcf") and (not head.startswith("##") or "\n#CHROM" not in "\n" + text)
        if not head or bad_vcf:
            die(f"{prog}: missing or empty {name} for tag {t} in {sw}")
    return fa[0], fb[0]


def done(cells, n, script):
    """Stop (exit 2) when no sweep of any cell had both tags called."""
    if n == 0:
        die(f"{Path(script).name}: no sweep with calls for both tags in {' '.join(cells)}")


def read_calls(vcf, script):
    """A calls VCF's text; a missing file, a 0-byte file or one without a #CHROM header stops the gate (exit 2)."""
    text = vcf.read_text() if vcf.is_file() else ""
    if "\n#CHROM" not in "\n" + text:
        die(f"{Path(script).name}: missing or empty calls {vcf}")
    return text


def vcf_field(fmt, info, key, default="."):
    """Read a per-sample VCF field from FORMAT first (VCFv4.5), falling back to INFO (VCFv4.2)."""
    val = fmt.get(key)
    if val not in (None, "", "."):
        return val
    val = info.get(key)
    return default if val in (None, "", ".") else val


def vcf_flag(fmt, info, key):
    """Boolean VCF flag check: FORMAT '1'/'true'/'yes' (VCFv4.5) or INFO flag presence (VCFv4.2)."""
    val = fmt.get(key)
    if val not in (None, "", "."):
        return val.strip().lower() in ("1", "true", "yes")
    return key in info


def vcf_filter(fmt, filt_col):
    """Per-sample filter: FORMAT/FT (VCFv4.5) falling back to record FILTER (VCFv4.2)."""
    ft = fmt.get("FT")
    return ft if ft not in (None, "", ".") else filt_col
