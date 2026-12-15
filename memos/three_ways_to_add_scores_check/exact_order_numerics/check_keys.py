"""Check the error bound of the keys directly.

exact_order.R gives each draw a key L, the log of its sum of (r/n)^e
computed in doubles, and a bound eps on the error of L. The bound is derived
by hand (comment above key_bound() in exact_order.R). This script recomputes
L for some draws with Python's decimal module at 40 digits and reports the
largest |L - L_true| / eps. A ratio below 1 for every draw is what the
derivation promises; the derivation leaves a factor of 50 for the math
library, so ratios near 1/50 or below are expected.

Usage: python3 check_keys.py <outdir> <m> <draws> <how many draws> <zeta> [...]
Reads ranks_m<m>_D<draws>.bin and keys_..._zeta<zeta>.bin written by
test_b.R with every rank kept.
"""
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np


def main():
    outdir, m, D, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    n = 100_000
    kept = n - m if m > n // 2 else m
    ranks = np.fromfile(f"{outdir}/ranks_m{m}_D{D}.bin", dtype=np.int32).reshape(D, kept)
    with localcontext() as c:
        c.prec = 40
        ln = [Decimal(0)] + [Decimal(r).ln() for r in range(1, n + 1)]
        for zeta in sys.argv[5:]:
            frac = Fraction(zeta) - 1
            e = Decimal(frac.numerator) / Decimal(frac.denominator)
            keys = np.fromfile(f"{outdir}/keys_m{m}_D{D}_zeta{zeta}.bin", dtype=np.float64)
            L, eps = keys[:D], keys[D:]
            worst = 0.0
            worst_abs = 0.0
            for d in range(k):
                row = ranks[d]
                top = int(row.max())
                total = sum((e * (ln[int(r)] - ln[top])).exp() for r in row)
                true = e * (ln[top] - ln[n]) + total.ln()
                err = abs(Decimal(float(L[d])) - true)
                worst = max(worst, float(err) / float(eps[d]))
                worst_abs = max(worst_abs, float(err))
            print(f"m = {m}, zeta = {zeta}: {k} draws, largest |L - L_true| = {worst_abs:.2e}, "
                  f"largest |L - L_true| / eps = {worst:.2e}", flush=True)


if __name__ == "__main__":
    main()
