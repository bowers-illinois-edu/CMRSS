"""Floating storage with 60 digits at n = 100,000 and zeta = 50000: a check
of the model in regions.py by simulation.

Each statistic is stored with 60 significant digits, counted from its own
size. Two drawn statistics T and T' are unresolved when the stored values
differ by at most 2 m 10^-60 max(T, T'). The script draws 100,000
assignments of m treated among n, computes each statistic to about 75
significant digits, and counts the draws that are unresolved against a
neighbour in sorted order. regions.py predicts 76,698 of 100,000 for
m = 100 and 12,982 for m = 1,000.

Drawing. R1, the highest treated rank, has P(R1 <= r) = C(r, m) / C(n, m),
so it is drawn by inverting that distribution. Given R1 = r, the other
m - 1 treated ranks are a uniform draw from the r - 1 ranks below r. Only
those within 75 digits of x_R1 change the statistic at 75 digits, so the
script draws the status of those ranks one after another, each treated with
probability (treated units left) / (ranks left), and stops there.

Run from the root of the repository:
    python3 memos/three_ways_to_add_scores_check/exact_order_statistics/floating_sixty.py
"""
import math
from decimal import Decimal, getcontext

import numpy as np

getcontext().prec = 110
N_UNITS = 100_000
DRAWS = 100_000
DIGITS = 60
ZETA = 50000
P = ZETA - 1


def draw(m, rng):
    n = N_UNITS
    r = np.arange(m, n + 1)
    lg = np.vectorize(math.lgamma, otypes=[float])
    log_cdf = lg(r + 1) - lg(m + 1) - lg(r - m + 1) - (math.lgamma(n + 1) - math.lgamma(m + 1) - math.lgamma(n - m + 1))
    cdf = np.exp(log_cdf)
    r1 = r[np.searchsorted(cdf, rng.random(DRAWS))]
    # ranks below R1 within 75 digits: (s / R1)^P > 10^-75
    depth = int(math.ceil(N_UNITS * 75 * math.log(10) / P)) + 2
    left = np.full(DRAWS, m - 1)
    treated = np.zeros((DRAWS, depth), dtype=bool)
    for i in range(depth):
        below = r1 - 1 - i          # ranks left below R1 before rank R1 - 1 - i
        p = np.where(below > 0, left / np.maximum(below, 1), 0.0)
        t = rng.random(DRAWS) < p
        treated[:, i] = t
        left -= t
    return r1, treated, depth


def main():
    rng = np.random.default_rng(20261214)
    for m in (100, 1000):
        r1, treated, depth = draw(m, rng)
        # T / (x_n scale) = ((R1/(n+1))^P) * (1 + sum (s/R1)^P); compare by
        # log T at 100 digits, which orders the draws, then test neighbours.
        logs = []
        for d in range(DRAWS):
            R = Decimal(int(r1[d]))
            u = Decimal(1)
            for i in np.nonzero(treated[d])[0]:
                s = Decimal(int(r1[d]) - 1 - int(i))
                u += (s / R) ** P
            logs.append((R / Decimal(N_UNITS + 1)).ln() * P + u.ln())
        order = sorted(range(DRAWS), key=lambda d: logs[d])
        close = [False] * DRAWS
        bound = Decimal(2 * m) * Decimal(10) ** (-DIGITS)
        ties = 0
        for a, b in zip(order, order[1:]):
            same = (r1[a] == r1[b]) and np.array_equal(treated[a], treated[b])
            gap = logs[b] - logs[a]        # log(T_b / T_a), at least 0
            if gap <= bound:
                if same and m - 1 == treated[a].sum():
                    ties += 1              # the same draw twice: a true tie
                    continue
                close[a] = close[b] = True
        print(f"m = {m:5d}: draws unresolved against a neighbour at 60 floating digits: "
              f"{sum(close)} of {DRAWS} (true ties among neighbours: {ties})")


if __name__ == "__main__":
    main()
