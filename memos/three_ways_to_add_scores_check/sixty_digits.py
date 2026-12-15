"""Are 60 digits of the largest transformed rank enough at n = 100,000?

For the memo memos/summary_degrees_that_are_not_whole_numbers.qmd. Jake
asked on 2026-12-14 for this test before CMRSS stores transformed ranks as
whole numbers.

Each transformed rank phi(r/(n+1)) = (r/(n+1))^(zeta - 1) is at most 1. We
store floor(10^60 * phi) as a whole number, computed with 90 digits by
Python's decimal module. A rank whose transformed rank is below 10^-62 is
stored as 0. A stored value falls short of the true one by less than 1 unit
of 10^-60. The ranks stored as 0 add, over every one of them, less than
(n/zeta) * 10^-62, which is below 1 unit at these values of zeta. So a test
statistic of m transformed ranks falls short of its true value by less than
K + 1 units, where K is the number of ranks not stored as 0. Two statistics
whose stored values differ by more than 2 (K + 1) units are in the same
order as the true statistics. The script counts the drawn statistics that
have another drawn statistic within 2 (K + 1) units, which is the count of
statistics that the check in the memo would have to compute again with more
digits.

Only the treatment status of the K top units matters to the stored values.
So for each drawn assignment the script draws the status of those K units,
one after another, each with probability (treated units left) / (units
left). That gives each set of K statuses the probability it has under
complete randomization of m treated among n units.

Run from the root of the repository:
    python3 memos/three_ways_to_add_scores_check/sixty_digits.py
"""
import math
import time
from decimal import Decimal, getcontext

import numpy as np

getcontext().prec = 90
N_UNITS = 100_000
DRAWS = 100_000
DIGITS = 60
LIMB = 10 ** 15  # four pieces of 15 digits hold a number below 10^60


def zeta_values(n):
    """The values of zeta from the recommendations in Jake's deck of
    2026-12-11, rounded to two decimals as the memo proposes."""
    top = n / 2
    h = math.ceil(math.log((2 * top - 1) / (2 * 1.01 - 1)) / math.log(2.24)) + 1
    ratio = ((2 * top - 1) / (2 * 1.01 - 1)) ** (1 / (h - 1))
    return [round((1 + (2 * 1.01 - 1) * ratio ** i) / 2, 2) for i in range(h)]


def stored_scores(n, zeta):
    """floor(10^60 * phi) for the top K ranks, highest rank first."""
    power = Decimal(str(zeta)) - 1
    r_min = math.ceil((n + 1) * 10 ** (-62 / float(power)))
    scale = Decimal(10) ** DIGITS
    out = []
    for r in range(n, r_min - 1, -1):
        out.append(int(((Decimal(r) / Decimal(n + 1)) ** power * scale).to_integral_value(rounding="ROUND_FLOOR")))
    return out


def draw_statistics(n, m, scores, rng):
    """Stored test statistics of DRAWS assignments, as Python whole numbers."""
    k = len(scores)
    limbs = np.array([[s // LIMB ** j % LIMB for j in range(4)] for s in scores], dtype=np.int64)
    totals = np.zeros((DRAWS, 4), dtype=object)
    chunk = 5_000
    for start in range(0, DRAWS, chunk):
        size = min(chunk, DRAWS - start)
        left_treated = np.full(size, m, dtype=np.int64)
        treated = np.zeros((size, k), dtype=np.int64)
        for i in range(k):
            p = left_treated / (n - i)
            t = (rng.random(size) < p).astype(np.int64)
            treated[:, i] = t
            left_treated -= t
        # K is at most a few thousand, so each piece of the sum stays below 2^63.
        part = treated @ limbs
        totals[start:start + size] = part.astype(object)
    return [sum(int(totals[d, j]) * LIMB ** j for j in range(4)) for d in range(DRAWS)]


def main():
    rng = np.random.default_rng(20261214)
    zetas = zeta_values(N_UNITS)
    print("values of zeta for n = 100,000:", zetas)
    for zeta in zetas[-3:]:
        t0 = time.time()
        scores = stored_scores(N_UNITS, zeta)
        k = len(scores)
        bound = 2 * (k + 1)
        for m in (50_000, 1_000, 100):
            stats = sorted(draw_statistics(N_UNITS, m, scores, rng))
            close = [False] * DRAWS
            smallest_gap = None
            for d in range(1, DRAWS):
                gap = stats[d] - stats[d - 1]
                if gap <= bound:
                    close[d] = close[d - 1] = True
                if gap > 0 and (smallest_gap is None or gap < smallest_gap):
                    smallest_gap = gap
            print(f"zeta {zeta:>9}  K = {k:5d}  m = {m:6d}  "
                  f"statistics within 2(K+1) units of another: {sum(close):6d} of {DRAWS}  "
                  f"smallest nonzero gap: 10^{math.log10(smallest_gap) - DIGITS:.0f}  "
                  f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
