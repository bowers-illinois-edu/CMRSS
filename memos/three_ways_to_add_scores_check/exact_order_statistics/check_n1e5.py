"""Check the order that test_n1e5.R found, with Python's decimal module.

For each case (m, zeta) the R script wrote the drawn sets of treated ranks
and its order of the draws, with the sign it certified between each pair of
neighbours. This script
  1. finds the neighbours that 60 digits counted from the largest
     transformed rank cannot separate (the method of sixty_digits.py: stored
     values within 2 (K + 1) units of each other), the "close pairs";
  2. computes the sign of T(next) - T(previous) for a sample of neighbours
     without the R method's reduction: each statistic is the full sum of
     (r / (n + 1))^(zeta - 1) over its m treated ranks, computed in decimal
     with enough digits to beat the cancellation in the subtraction. The
     digits start at 60 and double until the difference exceeds its error
     bound;
  3. counts disagreements.
The sample is up to 1,500 close pairs, every pair the R method settled with
more than 40 bits or found tied, and 1,000 pairs that are not close.

Run from the root of the repository after test_n1e5.R:
    python3 memos/three_ways_to_add_scores_check/exact_order_statistics/check_n1e5.py <scratch dir>
"""
import csv
import math
import os
import random
import sys
from decimal import Decimal, Context, ROUND_FLOOR, MIN_EMIN
from multiprocessing import Pool

import numpy as np

N_UNITS = 100_000
N_DRAWS = 100_000


def term_logs(ranks, p):
    return p * np.log10(np.asarray(ranks, dtype=float) / (N_UNITS + 1))


def full_sign(args):
    """Sign of T(S1) - T(S2) from full sums, or None if 40,000 digits do
    not settle it."""
    s1, s2, zeta_str = args
    if set(s1) == set(s2):
        return 0, 0
    p_dec = Decimal(zeta_str) - 1
    p = float(p_dec)
    l1 = term_logs(s1, p)
    l2 = term_logs(s2, p)
    top = max(l1.max(), l2.max())
    digits = 60
    while digits <= 40_000:
        ctx = Context(prec=digits + 30, Emin=MIN_EMIN)
        keep = top - digits - 12          # smaller terms are skipped
        base = Decimal(N_UNITS + 1)

        def total(s, l):
            t = Decimal(0)
            used = 0
            for r, lr in zip(s, l):
                if lr >= keep:
                    t = ctx.add(t, ctx.power(ctx.divide(Decimal(int(r)), base), p_dec))
                    used += 1
            return t, used, len(s) - used
        t1, u1, k1 = total(s1, l1)
        t2, u2, k2 = total(s2, l2)
        diff = ctx.subtract(t1, t2)
        # Each kept term and each sum is off by at most a few units in the
        # last of digits + 30 places; each skipped term is below
        # 10^(top - digits - 10).
        unit = Decimal(10) ** (Decimal(top).to_integral_value(rounding=ROUND_FLOOR) + 1 - (digits + 25))
        err = ctx.multiply(Decimal(4 * (u1 + u2) + 4), unit)
        err = ctx.add(err, ctx.multiply(Decimal(k1 + k2),
                                        Decimal(10) ** (Decimal(top).to_integral_value(rounding=ROUND_FLOOR) + 1 - digits - 10)))
        if abs(diff) > err:
            return (1 if diff > 0 else -1), digits
        digits *= 2
    return None, digits


def stored_sixty(zeta_str):
    """floor(10^60 x_r) for the top ranks, as sixty_digits.py stores them."""
    p = Decimal(zeta_str) - 1
    ctx = Context(prec=90, Emin=MIN_EMIN)
    r_min = math.ceil((N_UNITS + 1) * 10 ** (-62 / float(p)))
    scale = Decimal(10) ** 60
    out = {}
    for r in range(N_UNITS, r_min - 1, -1):
        x = ctx.power(ctx.divide(Decimal(r), Decimal(N_UNITS + 1)), p)
        out[r] = int(ctx.multiply(x, scale).to_integral_value(rounding=ROUND_FLOOR))
    return out, N_UNITS - r_min + 1


def main():
    scratch = sys.argv[1]
    rng = random.Random(20261214)
    cases = [(100, "50000"), (1000, "50000"), (100, "23238.89"), (1000, "23238.89")]
    for m, zeta_str in cases:
        tag = f"m{m}_z{zeta_str.replace('.', 'p')}"
        path = os.path.join(scratch, f"order_{tag}.csv")
        if not os.path.exists(path):
            print(f"{tag}: no order file")
            continue
        draws = np.fromfile(os.path.join(scratch, f"draws_m{m}.bin"), dtype=np.int32).reshape(N_DRAWS, m)
        rows = list(csv.DictReader(open(path)))
        order = [int(r["draw"]) - 1 for r in rows]
        sign = [None if r["sign_vs_previous"] == "NA" else int(float(r["sign_vs_previous"])) for r in rows]
        how = [r["how"] for r in rows]

        stored, k = stored_sixty(zeta_str)
        r_min = min(stored)
        value = [0] * N_DRAWS
        rows_i, cols_i = np.nonzero(draws >= r_min)
        for i, j in zip(rows_i, cols_i):
            value[i] += stored[int(draws[i, j])]
        bound = 2 * (k + 1)
        close = [abs(value[order[i]] - value[order[i - 1]]) <= bound for i in range(1, N_DRAWS)]
        n_close = sum(close)
        in_close = set()
        for i in range(1, N_DRAWS):
            if close[i - 1]:
                in_close.add(order[i])
                in_close.add(order[i - 1])

        positions = list(range(1, N_DRAWS))
        close_pos = [i for i in positions if close[i - 1]]
        far_pos = [i for i in positions if not close[i - 1]]
        special = [i for i in positions if how[i] not in ("rule", "bits 40")]
        sample = sorted(set(rng.sample(close_pos, min(1500, len(close_pos)))
                            + rng.sample(far_pos, min(1000, len(far_pos))) + special))
        jobs = [(list(draws[order[i]]), list(draws[order[i - 1]]), zeta_str) for i in sample]
        with Pool(12) as pool:
            got = pool.map(full_sign, jobs, chunksize=8)
        agree = sum(1 for i, (s, _) in zip(sample, got) if s == sign[i])
        undecided = sum(1 for s, _ in got if s is None)
        deepest = max(dg for _, dg in got)
        n_close_sample = sum(1 for i in sample if close[i - 1])
        print(f"zeta {zeta_str}, m = {m}: K = {k}; neighbours that 60 fixed digits cannot separate: "
              f"{n_close} of {N_DRAWS - 1} (draws in such a pair: {len(in_close)})")
        print(f"    checked {len(sample)} neighbours ({n_close_sample} close, "
              f"{len(special)} settled above 40 bits or tied): decimal agrees on {agree}, "
              f"disagrees on {len(sample) - agree - undecided}, undecided {undecided}; "
              f"most digits needed {deepest}")
        ties = sum(1 for i in sample if sign[i] == 0)
        print(f"    ties among checked neighbours: {ties}")


if __name__ == "__main__":
    main()
