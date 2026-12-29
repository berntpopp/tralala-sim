"""Stdlib-only 12-feature locus-bag realism critic (ported from e1bag2.py).

    python3 -I tools/critic.py REAL.tsv SIM.tsv --name RUN [--seed 1] [--split train]
    python3 -I tools/critic.py REAL.tsv SIM.tsv --name RUN --split sealed_holdout --unlock-sealed-holdout

Pools per-read edit features into one 12-feature (+ period, units context) bag per locus per side,
depth-matched per locus (k = min(n_A, n_B) >= min_depth). Evaluates a pure-Python histogram gradient-boosted
tree classifier under chromosome-grouped K-fold CV (zero cross-chromosome leakage), reports ROC AUC with a
locus-level bootstrap 95% CI, and runs two-sided sign-flip permutation tests on every paired bag feature.

Exit codes: 0 = ok, 2 = sealed holdout without unlock / invalid input / insufficient loci.
"""
import argparse
import bisect
import csv
import hashlib
import heapq
import math
import random
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

CRITIC_VERSION = "critic-v1"
CHROM_RE = re.compile(r"^chr(?:[0-9]+|[XY])$")
TRAIN_CHROMS = frozenset(f"chr{i}" for i in range(1, 19))
HOLDOUT_CHROMS = frozenset({"chr19", "chr20", "chr21", "chr22", "chrX"})
REV_TOKENS = frozenset({"1", "-", "True", "true"})

REQ_COLS = (
    "locus", "period", "units", "off_units", "nonunit",
    "flank_ins", "flank_del", "flank_ins_bp", "flank_del_bp",
    "strand", "flank_sub",
)
BAG_FEATURES = (
    "period", "units",
    "slip_rate", "tail2", "bias", "off_var", "nonunit",
    "flank_ins", "flank_del", "flank_bp", "flank_sub",
    "sub_vm", "sub_indel_corr", "strand_asym",
)
PAIRED_FEATURES = (
    "slip_rate", "tail2", "bias", "off_var", "nonunit",
    "flank_ins", "flank_del", "flank_bp", "flank_sub",
    "sub_vm", "sub_indel_corr", "strand_asym",
)


def die(msg):
    """Print an error message to stderr and exit with code 2."""
    print(f"critic.py: {msg}", file=sys.stderr)
    sys.exit(2)


def provenance(script_path, split, seed):
    p = Path(script_path).resolve()
    sha = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    try:
        git = subprocess.run(
            ["git", "-C", str(p.parent), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        git = "none"
    return f"# {p.name} version:{CRITIC_VERSION} sha256:{sha} git:{git} split:{split} seed:{seed}"


def chrom_of(locus):
    chrom = locus.split("_", 1)[0]
    if not CHROM_RE.match(chrom):
        die(f"locus id must start with chrN_ (got {locus!r})")
    return chrom


def load_reads(path, allowed_chroms):
    """Read per-read TSV into {locus: list[tuple]} keeping only loci on allowed_chroms."""
    p = Path(path)
    if not p.is_file():
        die(f"missing input TSV {path}")
    by_locus = defaultdict(list)
    seen_chroms = set()
    with p.open(newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if not rd.fieldnames:
            die(f"empty TSV {path}")
        missing = [c for c in REQ_COLS if c not in rd.fieldnames]
        if missing:
            die(f"{path}: missing required columns {missing}")
        for row in rd:
            loc = row["locus"].strip()
            if not loc:
                die(f"{path}: empty locus id")
            ch = chrom_of(loc)
            seen_chroms.add(ch)
            if ch not in allowed_chroms:
                continue
            try:
                rec = (
                    float(row["period"]),
                    float(row["units"]),
                    float(row["off_units"]),
                    float(row["nonunit"]),
                    float(row["flank_ins"]),
                    float(row["flank_del"]),
                    float(row["flank_ins_bp"]),
                    float(row["flank_del_bp"]),
                    row["strand"].strip() in REV_TOKENS,
                    float(row["flank_sub"]),
                )
            except (TypeError, ValueError) as exc:
                die(f"{path}: malformed numeric field at locus {loc}: {exc}")
            by_locus[loc].append(rec)
    if len(seen_chroms) > 25:
        die(f"{path}: too many distinct chromosomes ({len(seen_chroms)} > 25)")
    return by_locus


def sample_var(xs, mean):
    n = len(xs)
    if n < 2:
        return 0.0
    return sum((x - mean) * (x - mean) for x in xs) / (n - 1)


def pearson_corr(xs, ys):
    n = len(xs)
    if n < 2:
        return math.nan
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = syy = sxy = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        dy = y - my
        sxx += dx * dx
        syy += dy * dy
        sxy += dx * dy
    if sxx <= 0.0 or syy <= 0.0:
        return math.nan
    return max(-1.0, min(1.0, sxy / math.sqrt(sxx * syy)))


def summarize_bag(recs):
    """Aggregate depth-matched reads for one (locus, side) into the 14-element BAG feature tuple."""
    n = len(recs)
    period = recs[0][0]
    units = recs[0][1]
    offs = [r[2] for r in recs]
    nonunits = [r[3] for r in recs]
    fins = [r[4] for r in recs]
    fdels = [r[5] for r in recs]
    fbps = [r[6] + r[7] for r in recs]
    fsubs = [r[9] for r in recs]
    findels = [r[4] + r[5] for r in recs]

    slips = [1.0 if (abs(o) > 0.5 and nu == 0.0) else 0.0 for o, nu in zip(offs, nonunits)]
    slip_rate = sum(slips) / n
    tail2 = sum(1.0 for o in offs if abs(o) > 1.5) / n
    bias = sum((1.0 if r > 0 else -1.0 if r < 0 else 0.0) for r in (round(o) for o in offs)) / n
    off_mean = sum(offs) / n
    off_var = sample_var(offs, off_mean)
    nu_mean = sum(nonunits) / n
    fi_mean = sum(fins) / n
    fd_mean = sum(fdels) / n
    fbp_mean = sum(fbps) / n
    fsub_mean = sum(fsubs) / n
    sub_vm = sample_var(fsubs, fsub_mean) / max(fsub_mean, 1e-9)
    sub_indel_corr = pearson_corr(fsubs, findels)

    plus_s = [s for s, r in zip(slips, recs) if not r[8]]
    minus_s = [s for s, r in zip(slips, recs) if r[8]]
    if len(plus_s) >= 2 and len(minus_s) >= 2:
        strand_asym = (sum(plus_s) / len(plus_s)) - (sum(minus_s) / len(minus_s))
    else:
        strand_asym = math.nan

    return (
        period, units, slip_rate, tail2, bias, off_var, nu_mean,
        fi_mean, fd_mean, fbp_mean, fsub_mean, sub_vm, sub_indel_corr, strand_asym,
    )


def build_bags(reads_a, reads_b, min_depth, rng):
    """Depth-match common loci (k = min(n_A, n_B) >= min_depth) and return paired bag rows."""
    common = sorted(set(reads_a) & set(reads_b))
    rows = []
    for loc in common:
        ra, rb = reads_a[loc], reads_b[loc]
        k = min(len(ra), len(rb))
        if k < min_depth:
            continue
        sa = rng.sample(ra, k) if len(ra) > k else list(ra)
        sb = rng.sample(rb, k) if len(rb) > k else list(rb)
        ch = chrom_of(loc)
        rows.append((loc, ch, 0, summarize_bag(sa)))
        rows.append((loc, ch, 1, summarize_bag(sb)))
    return rows


def group_kfold(groups, n_splits=5):
    """Deterministic GroupKFold matching sklearn's greedy count-balanced assignment."""
    counts = defaultdict(int)
    for g in groups:
        counts[g] += 1
    unique = sorted(counts.keys(), key=lambda g: (-counts[g], g))
    if len(unique) < 2:
        die(f"need at least 2 distinct chromosomes for grouped CV (got {len(unique)})")
    k = min(n_splits, len(unique))
    fold_sizes = [0] * k
    group_to_fold = {}
    for g in unique:
        best = min(range(k), key=lambda i: (fold_sizes[i], i))
        group_to_fold[g] = best
        fold_sizes[best] += counts[g]
    folds = []
    for f in range(k):
        tr = [i for i, g in enumerate(groups) if group_to_fold[g] != f]
        te = [i for i, g in enumerate(groups) if group_to_fold[g] == f]
        folds.append((tr, te))
    return folds


def roc_auc(y_true, scores):
    """Exact ROC AUC via Mann-Whitney U with midrank ties."""
    n_pos = sum(1 for y in y_true if y == 1)
    n_neg = len(y_true) - n_pos
    if n_pos == 0 or n_neg == 0:
        return 0.5
    order = sorted(range(len(scores)), key=scores.__getitem__)
    rank_sum = 0.0
    i = 0
    n = len(order)
    while i < n:
        j = i + 1
        sv = scores[order[i]]
        while j < n and scores[order[j]] == sv:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        for idx in order[i:j]:
            if y_true[idx] == 1:
                rank_sum += avg_rank
        i = j
    return (rank_sum - n_pos * (n_pos + 1) * 0.5) / (n_pos * n_neg)


def fit_binner(xs_rows, n_feat, max_bins=64):
    """Compute per-feature quantile bin edges on training rows only; bin max_bins is reserved for NaN."""
    edges = []
    for j in range(n_feat):
        vals = sorted(r[j] for r in xs_rows if math.isfinite(r[j]))
        if not vals or vals[0] == vals[-1]:
            edges.append(())
            continue
        uniq = []
        last = None
        for v in vals:
            if v != last:
                uniq.append(v)
                last = v
        if len(uniq) <= max_bins:
            th = tuple(0.5 * (uniq[i] + uniq[i + 1]) for i in range(len(uniq) - 1))
        else:
            step = len(vals) / max_bins
            raw = [vals[min(len(vals) - 1, int(round((b + 1) * step)) - 1)] for b in range(max_bins - 1)]
            th_list = []
            for v in raw:
                if not th_list or v > th_list[-1]:
                    th_list.append(v)
            if th_list and th_list[-1] >= vals[-1]:
                th_list.pop()
            th = tuple(th_list)
        edges.append(th)
    return edges


def bin_matrix(xs_rows, edges, miss_bin):
    """Transform row matrix into column-major binned lists (len = n_feat)."""
    n_feat = len(edges)
    cols = []
    br = bisect.bisect_right
    isf = math.isfinite
    for j in range(n_feat):
        th = edges[j]
        if not th:
            cols.append([0 if isf(r[j]) else miss_bin for r in xs_rows])
        else:
            cols.append([br(th, r[j]) if isf(r[j]) else miss_bin for r in xs_rows])
    return cols


def build_hists(idxs, cols, g, h, n_bins):
    """Build per-feature (grad_sum, hess_sum, count) histograms over sample indices."""
    hists = []
    for col in cols:
        gs = [0.0] * n_bins
        hs = [0.0] * n_bins
        cs = [0] * n_bins
        for i in idxs:
            b = col[i]
            gs[b] += g[i]
            hs[b] += h[i]
            cs[b] += 1
        hists.append((gs, hs, cs))
    return hists


def sub_hists(parent, child):
    out = []
    for (pg, ph, pc), (cg, ch, cc) in zip(parent, child):
        out.append((
            [a - b for a, b in zip(pg, cg)],
            [a - b for a, b in zip(ph, ch)],
            [a - b for a, b in zip(pc, cc)],
        ))
    return out


def best_split(hists, tot_g, tot_h, tot_c, edges, miss_bin, min_leaf, l2):
    """Find best (gain, feat, bin_th, missing_goes_left) across all features."""
    parent_score = (tot_g * tot_g) / (tot_h + l2)
    best_gain = 1e-7
    best = None
    for j, (gs, hs, cs) in enumerate(hists):
        n_active = len(edges[j]) + 1
        if n_active <= 1:
            continue
        mg, mh, mc = gs[miss_bin], hs[miss_bin], cs[miss_bin]
        # Scan left-to-right with missing sent right, and if missing present also test missing sent left.
        lg = lh = 0.0
        lc = 0
        for b in range(n_active - 1):
            lg += gs[b]
            lh += hs[b]
            lc += cs[b]
            rc = tot_c - lc
            if lc >= min_leaf and rc >= min_leaf:
                rg = tot_g - lg
                rh = tot_h - lh
                gain = (lg * lg) / (lh + l2) + (rg * rg) / (rh + l2) - parent_score
                if gain > best_gain:
                    best_gain = gain
                    best = (gain, j, b, False)
            if mc > 0:
                lc_m = lc + mc
                rc_m = tot_c - lc_m
                if lc_m >= min_leaf and rc_m >= min_leaf:
                    lg_m = lg + mg
                    lh_m = lh + mh
                    rg_m = tot_g - lg_m
                    rh_m = tot_h - lh_m
                    gain = (lg_m * lg_m) / (lh_m + l2) + (rg_m * rg_m) / (rh_m + l2) - parent_score
                    if gain > best_gain:
                        best_gain = gain
                        best = (gain, j, b, True)
    return best


def partition_indices(idxs, col, bth, miss_bin, miss_left):
    l_idx, r_idx = [], []
    if miss_left:
        for i in idxs:
            b = col[i]
            (l_idx if b <= bth or b == miss_bin else r_idx).append(i)
    else:
        for i in idxs:
            (l_idx if col[i] <= bth else r_idx).append(i)
    return l_idx, r_idx


def fit_one_tree(cols, g, h, edges, miss_bin, max_leaves, min_leaf, l2):
    """Grow one leaf-wise gradient-boosted tree using histogram subtraction."""
    n = len(g)
    n_bins = miss_bin + 1
    root_idxs = list(range(n))
    tot_g, tot_h = sum(g), sum(h)
    root_hists = build_hists(root_idxs, cols, g, h, n_bins)
    # Node tuple: [feat, bin_th, miss_left, left_id, right_id, value] (feat == -1 => leaf)
    nodes = [[-1, 0, False, -1, -1, -tot_g / (tot_h + l2)]]
    node_state = {0: (root_idxs, root_hists, tot_g, tot_h, n)}
    heap = []
    sp = best_split(root_hists, tot_g, tot_h, n, edges, miss_bin, min_leaf, l2)
    if sp is not None:
        heapq.heappush(heap, (-sp[0], 0, sp))
    leaves = 1
    while heap and leaves < max_leaves:
        _, nid, (_, feat, bth, miss_left) = heapq.heappop(heap)
        idxs, hists, tg, th, _ = node_state.pop(nid)
        l_idx, r_idx = partition_indices(idxs, cols[feat], bth, miss_bin, miss_left)
        if len(l_idx) < min_leaf or len(r_idx) < min_leaf:
            continue
        lg = sum(g[i] for i in l_idx)
        lh = sum(h[i] for i in l_idx)
        rg, rh = tg - lg, th - lh
        lid = len(nodes)
        rid = lid + 1
        nodes[nid] = [feat, bth, miss_left, lid, rid, 0.0]
        nodes.append([-1, 0, False, -1, -1, -lg / (lh + l2)])
        nodes.append([-1, 0, False, -1, -1, -rg / (rh + l2)])
        leaves += 1
        if leaves >= max_leaves:
            break
        if len(l_idx) <= len(r_idx):
            l_hists = build_hists(l_idx, cols, g, h, n_bins)
            r_hists = sub_hists(hists, l_hists)
        else:
            r_hists = build_hists(r_idx, cols, g, h, n_bins)
            l_hists = sub_hists(hists, r_hists)
        for cid, cidx, chists, cg, ch_v in ((lid, l_idx, l_hists, lg, lh), (rid, r_idx, r_hists, rg, rh)):
            if len(cidx) >= 2 * min_leaf:
                csp = best_split(chists, cg, ch_v, len(cidx), edges, miss_bin, min_leaf, l2)
                if csp is not None:
                    node_state[cid] = (cidx, chists, cg, ch_v, len(cidx))
                    heapq.heappush(heap, (-csp[0], cid, csp))
    return nodes


def predict_tree_cols(nodes, cols, miss_bin, n):
    out = [0.0] * n
    for i in range(n):
        nid = 0
        while True:
            feat, bth, miss_left, lid, rid, val = nodes[nid]
            if feat == -1:
                out[i] = val
                break
            b = cols[feat][i]
            if b <= bth or (miss_left and b == miss_bin):
                nid = lid
            else:
                nid = rid
    return out


def fit_predict_hgb(tr_x, tr_y, te_x, max_iter=200, lr=0.05, max_leaves=15, min_leaf=20, l2=1.0, max_bins=64):
    """Fit pure-Python histogram GBDT on tr_x/tr_y and return predicted probabilities on te_x."""
    n_tr = len(tr_y)
    n_te = len(te_x)
    n_feat = len(tr_x[0])
    min_leaf_eff = min(min_leaf, max(2, n_tr // 10))
    edges = fit_binner(tr_x, n_feat, max_bins=max_bins)
    miss_bin = max_bins
    tr_cols = bin_matrix(tr_x, edges, miss_bin)
    te_cols = bin_matrix(te_x, edges, miss_bin)

    p0 = sum(tr_y) / max(1, n_tr)
    p0 = min(1.0 - 1e-6, max(1e-6, p0))
    f0 = math.log(p0 / (1.0 - p0))
    f_tr = [f0] * n_tr
    f_te = [f0] * n_te
    exp = math.exp

    for _ in range(max_iter):
        g = [0.0] * n_tr
        h = [0.0] * n_tr
        for i in range(n_tr):
            fi = f_tr[i]
            p = 1.0 / (1.0 + exp(-fi)) if fi >= 0.0 else exp(fi) / (1.0 + exp(fi))
            g[i] = p - tr_y[i]
            h[i] = max(p * (1.0 - p), 1e-12)
        tree = fit_one_tree(tr_cols, g, h, edges, miss_bin, max_leaves, min_leaf_eff, l2)
        if tree[0][0] == -1:
            break
        pred_tr = predict_tree_cols(tree, tr_cols, miss_bin, n_tr)
        pred_te = predict_tree_cols(tree, te_cols, miss_bin, n_te)
        for i in range(n_tr):
            f_tr[i] += lr * pred_tr[i]
        for i in range(n_te):
            f_te[i] += lr * pred_te[i]

    probs = []
    for fi in f_te:
        probs.append(1.0 / (1.0 + exp(-fi)) if fi >= 0.0 else exp(fi) / (1.0 + exp(fi)))
    return probs


def percentile(sorted_vals, pct):
    if not sorted_vals:
        return math.nan
    pos = (pct / 100.0) * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = min(len(sorted_vals) - 1, lo + 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def bootstrap_auc_ci(y_true, scores, loci, rng, n_boot=200):
    by_loc = defaultdict(list)
    for i, loc in enumerate(loci):
        by_loc[loc].append(i)
    uniq = sorted(by_loc)
    m = len(uniq)
    aucs = []
    for _ in range(n_boot):
        pick = [idx for loc in (uniq[rng.randrange(m)] for _ in range(m)) for idx in by_loc[loc]]
        aucs.append(roc_auc([y_true[i] for i in pick], [scores[i] for i in pick]))
    aucs.sort()
    return percentile(aucs, 2.5), percentile(aucs, 97.5)


def paired_feature_tests(rows, rng, n_perm=2000):
    """For each of the 12 behavioral features, compute mean A, mean B, mean(B-A), and 2-sided sign-flip p."""
    by_loc = defaultdict(dict)
    for loc, _, y, feat in rows:
        by_loc[loc][y] = feat
    locs = sorted(by_loc)
    out = []
    for fname in PAIRED_FEATURES:
        j = BAG_FEATURES.index(fname)
        vals_a, vals_b, diffs = [], [], []
        for loc in locs:
            va = by_loc[loc][0][j]
            vb = by_loc[loc][1][j]
            if math.isfinite(va):
                vals_a.append(va)
            if math.isfinite(vb):
                vals_b.append(vb)
            if math.isfinite(va) and math.isfinite(vb):
                diffs.append(vb - va)
        ma = sum(vals_a) / len(vals_a) if vals_a else math.nan
        mb = sum(vals_b) / len(vals_b) if vals_b else math.nan
        if not diffs:
            out.append((fname, ma, mb, math.nan, 1.0))
            continue
        obs = sum(diffs) / len(diffs)
        abs_obs = abs(obs)
        ge = 0
        inv_n = 1.0 / len(diffs)
        for _ in range(n_perm):
            s = 0.0
            for d in diffs:
                s += d if rng.getrandbits(1) else -d
            if abs(s * inv_n) >= abs_obs - 1e-15:
                ge += 1
        p = (1 + ge) / (n_perm + 1)
        out.append((fname, ma, mb, obs, p))
    return out


def evaluate_bags(rows, seed=1, n_splits=5, n_boot=200, n_perm=2000, max_iter=200, lr=0.05, max_leaves=15):
    """Run chromosome-grouped CV, bootstrap AUC CI, and paired feature tests on built bag rows."""
    if not rows:
        die("no paired locus bags to evaluate")
    loci = [r[0] for r in rows]
    chroms = [r[1] for r in rows]
    ys = [r[2] for r in rows]
    xs = [r[3] for r in rows]

    folds = group_kfold(chroms, n_splits=n_splits)
    preds = [0.5] * len(rows)
    for tr, te in folds:
        tr_chroms = {chroms[i] for i in tr}
        te_chroms = {chroms[i] for i in te}
        if tr_chroms & te_chroms:
            die("internal error: cross-chromosome fold leakage detected")
        te_probs = fit_predict_hgb(
            [xs[i] for i in tr], [ys[i] for i in tr], [xs[i] for i in te],
            max_iter=max_iter, lr=lr, max_leaves=max_leaves,
        )
        for i, p in zip(te, te_probs):
            preds[i] = p

    rng = random.Random(seed)
    auc = roc_auc(ys, preds)
    ci_lo, ci_hi = bootstrap_auc_ci(ys, preds, loci, rng, n_boot=n_boot)
    paired = paired_feature_tests(rows, rng, n_perm=n_perm)
    return {
        "auc": auc,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "n_loci": len(set(loci)),
        "n_chroms": len(set(chroms)),
        "n_folds": len(folds),
        "preds": preds,
        "folds": folds,
        "paired": paired,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("real_tsv", type=Path, help="per-read feature TSV for real/reference reads (side A, y=0)")
    ap.add_argument("sim_tsv", type=Path, help="per-read feature TSV for simulated/candidate reads (side B, y=1)")
    ap.add_argument("--name", default="run", help="label printed in output rows (default: run)")
    ap.add_argument("--seed", type=int, default=1, help="deterministic RNG seed (default: 1)")
    ap.add_argument("--min-depth", type=int, default=5, help="minimum matched reads per locus (default: 5)")
    ap.add_argument("--folds", type=int, default=5, help="chromosome-grouped CV folds (default: 5)")
    ap.add_argument("--boot", type=int, default=200, help="locus bootstrap resamples for 95%% CI (default: 200)")
    ap.add_argument("--perm", type=int, default=2000, help="sign-flip permutations per feature (default: 2000)")
    ap.add_argument("--trees", type=int, default=200, help="boosting iterations per fold (default: 200)")
    ap.add_argument("--split", choices=("train", "sealed_holdout"), default="train",
                    help="chromosome split: train (chr1-18) or sealed_holdout (chr19-22,X; locked)")
    ap.add_argument("--unlock-sealed-holdout", action="store_true",
                    help="required explicit unlock to evaluate --split sealed_holdout")
    args = ap.parse_args(argv)

    if args.split == "sealed_holdout" and not args.unlock_sealed_holdout:
        die("sealed_holdout is locked; pass --unlock-sealed-holdout only for pre-registered final evaluation")
    if args.min_depth < 1:
        die("--min-depth must be >= 1")
    if args.folds < 2 or args.boot < 1 or args.perm < 1 or args.trees < 1:
        die("--folds must be >= 2 and --boot/--perm/--trees must be >= 1")

    allowed = TRAIN_CHROMS if args.split == "train" else HOLDOUT_CHROMS
    reads_a = load_reads(args.real_tsv, allowed)
    reads_b = load_reads(args.sim_tsv, allowed)
    rng = random.Random(args.seed)
    rows = build_bags(reads_a, reads_b, args.min_depth, rng)
    if not rows:
        die(f"0 common loci with depth >= {args.min_depth} in split={args.split}")

    res = evaluate_bags(
        rows, seed=args.seed, n_splits=args.folds, n_boot=args.boot, n_perm=args.perm, max_iter=args.trees,
    )
    print(provenance(__file__, args.split, args.seed))
    print(
        f"{args.name}\tbag\tAUC {res['auc']:.3f} ({res['ci_lo']:.3f}-{res['ci_hi']:.3f})\t"
        f"loci {res['n_loci']}\tchroms {res['n_chroms']}\tfolds {res['n_folds']}"
    )
    for fname, ma, mb, diff, p in res["paired"]:
        fmt = lambda v: f"{v:.5f}" if math.isfinite(v) else "nan"  # noqa: E731
        dfmt = f"{diff:+.5f}" if math.isfinite(diff) else "nan"
        print(f"{args.name}\tpaired\t{fname}\tA {fmt(ma)}\tB {fmt(mb)}\tB-A {dfmt}\tp {p:.4f}")


if __name__ == "__main__":
    main()
