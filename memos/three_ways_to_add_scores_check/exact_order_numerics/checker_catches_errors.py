"""Does check_b.py notice a wrong order? Give it the orders from two methods
that are known to fail and count what it reports.

Method 1 stores floor(10^60 (r/n)^e) for each rank, 60 digits of the largest
score, as sixty_digits.py does, and adds them as whole numbers; equal stored
sums are treated as ties. Method 2 adds ordinary doubles (r/n)^e, as R does.
Each gives a grp for the draws written by test_b.R; the neighbouring pairs of
that order are checked with sign_diff() from check_b.py.

Usage: python3 checker_catches_errors.py <outdir> <m> <draws> <zeta>
"""
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

from check_b import sign_diff


def check_order(ranks, grp, a, q):
    order = np.argsort(grp, kind="stable")
    wrong_ties = wrong_order = 0
    for i in range(len(order) - 1):
        lo, hi = order[i], order[i + 1]
        s, _ = sign_diff(ranks[hi], ranks[lo], a, q)
        if grp[lo] == grp[hi]:
            wrong_ties += s != 0
        else:
            wrong_order += s != 1
    return wrong_ties, wrong_order


def main():
    outdir, m, D, zeta = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    n = 100_000
    frac = Fraction(zeta) - 1
    a, q = frac.numerator, frac.denominator
    ranks = np.fromfile(f"{outdir}/ranks_m{m}_D{D}.bin", dtype=np.int32).reshape(D, m)

    # Method 1: 60 digits of the largest score.
    getcontext().prec = 90
    e = Decimal(a) / Decimal(q)
    scale = Decimal(10) ** 60
    stored = {}
    for r in range(n, 0, -1):
        v = int(((Decimal(r) / Decimal(n)) ** e * scale).to_integral_value(rounding="ROUND_FLOOR"))
        if v == 0:
            break
        stored[r] = v
    sums = [sum(stored.get(int(r), 0) for r in row[:400]) for row in ranks]
    _, grp1 = np.unique(np.array([str(s).zfill(70) for s in sums]), return_inverse=True)

    # Method 2: ordinary doubles.
    w = (np.arange(1, n + 1) / n) ** (a / q)
    dsum = w[ranks - 1].sum(axis=1)
    _, grp2 = np.unique(dsum, return_inverse=True)

    for name, grp in (("60 digits of the largest score", grp1), ("ordinary doubles", grp2)):
        ties, order = check_order(ranks, grp, a, q)
        print(f"m = {m}, zeta = {zeta}, {name}: {len(np.unique(grp))} distinct values of {D}; "
              f"neighbouring pairs reported as wrong ties {ties}, wrong order {order}", flush=True)


if __name__ == "__main__":
    main()
