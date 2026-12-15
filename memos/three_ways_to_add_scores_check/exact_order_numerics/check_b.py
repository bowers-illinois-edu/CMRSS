"""Test (b): check the exact order that test_b.R found, with arithmetic that
shares no code with it.

test_b.R writes, for each case, the treated ranks of every draw and grp, a
whole number per draw that is meant to be larger exactly when the statistic
is larger on paper and equal exactly when the statistics are equal. If every
pair of draws next to each other in the order of grp is ordered correctly
(the smaller grp has the smaller statistic, equal grp has identical treated
ranks), then by transitivity every pair of draws is ordered correctly. This
script checks all 99,999 neighbouring pairs.

For one pair it drops the ranks the two draws share, which changes no
difference, and evaluates sum_A (r/R)^e - sum_B (r/R)^e, R the largest rank
left, with Python's decimal module: (r/R)^e = exp(e (ln r - ln R)), with ln
and exp correctly rounded at `digits` + 30 significant digits. A term whose
size, from an ordinary double estimate, is below 10^-(digits + 10) is left
out and counted. With e < 10^5 and ranks below 10^6 each kept term is off by
less than 10^-(digits + 20), so the difference is off by less than
kept * 10^-(digits + 20) + left_out * 10^-(digits + 9). When the difference is
larger than that, its sign is proven; otherwise digits doubles, up to 6400.

With m > n/2 the files hold control units, and every sign is reversed.

It also checks the counts of the observed statistics: a count c is right
when the draw with the c-th largest grp is at or above the observed
statistic and the draw just below it is below.

Usage: python3 check_b.py <outdir> <m> <draws> <zeta> [<zeta> ...]
       [--closest N --random M --queries Q]
With --closest, only N + M neighbouring pairs are checked: the N whose logs
of the sums, computed in ordinary doubles, are closest, and M others drawn at
random; and only the first Q observed statistics. This is for small zeta,
where every rank counts and one pair can take 2,000 decimal terms.
"""
import math
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np

LN_CACHE = {}


def ln_at(r, prec):
    key = (r, prec)
    if key not in LN_CACHE:
        with localcontext() as c:
            c.prec = prec
            LN_CACHE[key] = Decimal(int(r)).ln()
    return LN_CACHE[key]


def sign_diff(S1, S2, a, q):
    """Sign of sum_{S1} r^(a/q) - sum_{S2} r^(a/q): 1, -1, 0 for identical
    sets, or None if 6400 digits do not settle it. Also returns the digits
    used."""
    A = np.setdiff1d(S1, S2, assume_unique=True)
    B = np.setdiff1d(S2, S1, assume_unique=True)
    if A.size == 0 and B.size == 0:
        return 0, 0
    if B.size == 0:
        return 1, 0
    if A.size == 0:
        return -1, 0
    R = int(max(A.max(), B.max()))
    e_float = a / q
    lg_a = e_float * np.log10(A / R)
    lg_b = e_float * np.log10(B / R)
    digits = 50
    while digits <= 6400:
        cutoff = -(digits + 10)
        keep_a = A[lg_a >= cutoff]
        keep_b = B[lg_b >= cutoff]
        left_out = (A.size - keep_a.size) + (B.size - keep_b.size)
        prec = digits + 30
        with localcontext() as c:
            c.prec = prec
            e = Decimal(a) / Decimal(q)
            lnR = ln_at(R, prec)
            total = Decimal(0)
            for r in keep_a:
                total += (e * (ln_at(r, prec) - lnR)).exp()
            for r in keep_b:
                total -= (e * (ln_at(r, prec) - lnR)).exp()
            bound = (Decimal(keep_a.size + keep_b.size) * Decimal(10) ** -(digits + 20)
                     + Decimal(left_out) * Decimal(10) ** -(digits + 9))
            if abs(total) > bound:
                return (1 if total > 0 else -1), digits
        digits *= 2
    return None, digits


def float_log_sums(ranks, e):
    """log of sum (r / r1)^e plus e log r1, in doubles, a chunk at a time."""
    out = np.empty(ranks.shape[0])
    for start in range(0, ranks.shape[0], 2000):
        block = ranks[start:start + 2000].astype(float)
        top = block.max(axis=1, keepdims=True)
        out[start:start + 2000] = (e * np.log(top[:, 0])
                                   + np.log(np.exp(e * np.log(block / top)).sum(axis=1)))
    return out


def main():
    args = sys.argv[1:]
    opts = {}
    for flag in ("--closest", "--random", "--queries"):
        if flag in args:
            i = args.index(flag)
            opts[flag] = int(args[i + 1])
            del args[i:i + 2]
    outdir, m, D = args[0], int(args[1]), int(args[2])
    zetas = args[3:]
    tag = f"m{m}_D{D}"
    # With m > n/2 test_b.R keeps the control units of each draw. A larger
    # treated sum is then a smaller control sum, so every comparison below
    # is made on the control units with the sign reversed.
    n = 100_000
    flip = m > n // 2
    kept = n - m if flip else m
    ranks = np.fromfile(f"{outdir}/ranks_{tag}.bin", dtype=np.int32).reshape(D, kept)
    queries = np.fromfile(f"{outdir}/queries_{tag}.bin", dtype=np.int32).reshape(-1, m)
    if flip:
        def complement(t):
            keep = np.ones(n + 1, dtype=bool)
            keep[0] = False
            keep[t] = False
            return np.nonzero(keep)[0][::-1].astype(np.int32)
        queries = np.array([complement(t) for t in queries[:opts.get("--queries", queries.shape[0])]])
    sgn = -1 if flip else 1
    for zeta in zetas:
        t0 = time.time()
        frac = Fraction(zeta) - 1
        a, q = frac.numerator, frac.denominator
        ztag = f"{tag}_zeta{zeta}"
        grp = np.fromfile(f"{outdir}/grp_{ztag}.bin", dtype=np.int32)
        qcounts = np.fromfile(f"{outdir}/qcounts_{ztag}.bin", dtype=np.int32)
        order = np.argsort(grp, kind="stable")
        wrong = unsettled = ties = 0
        digits_used = {}
        pairs = range(D - 1)
        if "--closest" in opts:
            logs = float_log_sums(ranks, a / q)
            gaps = np.abs(np.diff(logs[order]))
            closest = np.argsort(gaps, kind="stable")[:opts["--closest"]]
            rng = np.random.default_rng(20261214)
            others = rng.choice(D - 1, size=opts.get("--random", 0), replace=False)
            pairs = sorted(set(closest.tolist()) | set(others.tolist()))
        for i in pairs:
            lo, hi = order[i], order[i + 1]
            s, dg = sign_diff(ranks[hi], ranks[lo], a, q)
            s = None if s is None else sgn * s
            digits_used[dg] = digits_used.get(dg, 0) + 1
            if grp[lo] == grp[hi]:
                ties += 1
                if s != 0:
                    wrong += 1
            elif s is None:
                unsettled += 1
            elif s != 1:
                wrong += 1
        # Observed statistics.
        qwrong = qunsettled = 0
        for j in range(min(queries.shape[0], opts.get("--queries", queries.shape[0]))):
            t = queries[j]
            c = int(qcounts[j])
            if c > 0:
                s, _ = sign_diff(ranks[order[D - c]], t, a, q)
                s = None if s is None else sgn * s
                if s is None:
                    qunsettled += 1
                elif s < 0:
                    qwrong += 1
            if c < D:
                s, _ = sign_diff(t, ranks[order[D - c - 1]], a, q)
                s = None if s is None else sgn * s
                if s is None:
                    qunsettled += 1
                elif s != 1:
                    qwrong += 1
        nq = min(queries.shape[0], opts.get("--queries", queries.shape[0]))
        print(f"m = {m}, zeta = {zeta} (a/q = {a}/{q}): {len(pairs)} neighbouring pairs, "
              f"{ties} of them tied (identical treated ranks), wrong {wrong}, not settled {unsettled}; "
              f"digits needed: {dict(sorted(digits_used.items()))}; "
              f"{nq} observed statistics: counts wrong {qwrong}, not settled {qunsettled} "
              f"({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
