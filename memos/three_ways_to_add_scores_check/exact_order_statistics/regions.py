"""Where does a fixed number of digits order the drawn statistics?

Written 2026-12-14 for the team lead, beside sixty_digits.py in the folder
above. Run from the root of the repository:
    python3 memos/three_ways_to_add_scores_check/exact_order_statistics/regions.py

The model. A transformed rank is x_r = (r / (n + 1))^(zeta - 1), at most 1.
Store each one with D digits counted from the largest (fixed storage), or
with D digits counted from the largest transformed rank that the draw
treats (floating storage). Ranks whose transformed rank is below the
resolution of the storage are invisible: their treatment status changes the
stored statistic by less than the error bound. So two draws that treat the
same set of visible ranks cannot be told apart, unless they treat the same
set of ranks altogether (a true tie). The script counts, under complete
randomization of m treated among n, the share of N draws that share their
visible pattern with another draw but are not the same draw, and the
expected number of such pairs.

Fixed storage: the visible ranks are the L ranks with x_r > theta, the same
L for every draw, theta = 2 (K + 1) 10^-D as in sixty_digits.py.
Floating storage: the visible ranks are the draw's top treated rank R1 and
the L(R1) ranks below it with (r / R1)^(zeta - 1) > 2 m 10^-D.

The collision counts are hypergeometric probabilities under this window
model; the model itself is an approximation, checked against
sixty_digits_output.txt (nine cells) and floating_sixty.py (two cells). In
part 3 a second term, for draws with different visible patterns whose
statistics still fall within the error bound by chance, treats the
statistic as normal. That term is a heuristic and has not been checked by
simulation; it sets the 14 to 24 digits found when zeta is near 1.
"""
import math

import numpy as np

N_DRAWS = 100_000
# log Gamma elementwise; scipy is not installed, and math.lgamma is exact
# enough for counts below 10^6.
gammaln = np.vectorize(math.lgamma, otypes=[float])


def lch(a, b):
    """log C(a, b) elementwise, -inf where the count is 0."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a, b = np.broadcast_arrays(a, b)
    out = np.full(a.shape, -np.inf)
    ok = (b >= 0) & (b <= a)
    out[ok] = gammaln(a[ok] + 1) - gammaln(b[ok] + 1) - gammaln(a[ok] - b[ok] + 1)
    return out


def summarize(log_count, log_pi, n_draws):
    """Share of draws in a colliding pattern, and expected colliding pairs.

    log_count[i]: log of the number of patterns of kind i.
    log_pi[i]: log of the probability of one pattern of kind i.
    """
    pi = np.minimum(np.exp(log_pi), 1.0)
    weight = np.exp(log_count + log_pi)          # probability of kind i
    # 1 - (1 - pi)^(N - 1): the chance that another draw has the pattern.
    with np.errstate(divide="ignore"):
        share = np.sum(weight * -np.expm1((n_draws - 1) * np.log1p(-pi)))
    pairs = 0.5 * n_draws * (n_draws - 1) * np.sum(np.exp(log_count + 2 * log_pi))
    return share, pairs


def fixed_storage(n, m, zeta, digits, n_draws=N_DRAWS):
    p = zeta - 1
    # K as sixty_digits.py computes it: the ranks with x_r above 10^-(D+2)
    r_min = math.ceil((n + 1) * math.exp(max(-700.0, -(digits + 2) * math.log(10) / p)))
    k_stored = n - r_min + 1
    log_theta = math.log(2 * (k_stored + 1)) - digits * math.log(10)
    # x_r > theta  <=>  r > (n + 1) theta^(1/p), kept in range: theta at or
    # above 1 hides every rank, and a power below e^-700 hides none.
    power = min(0.0, max(-700.0, log_theta / p))
    L = max(0, min(n, n - math.floor((n + 1) * math.exp(power))))
    j = np.arange(0, min(L, m) + 1)
    log_count = lch(L, j)
    log_pi = lch(n - L, m - j) - lch(n, m)
    # A pattern that holds all m treated units fixes the whole draw, so a
    # collision there is a true tie, not a failure.
    keep = j < m
    return (L,) + summarize(log_count[keep], log_pi[keep], n_draws)


def floating_storage(n, m, zeta, digits, n_draws=N_DRAWS):
    p = zeta - 1
    if m < 2:
        return 0.0, 0.0   # one treated rank: the stored value fixes the draw
    log_theta = math.log(2 * m) - digits * math.log(10)
    # The top treated rank R1 is below n - 60 n / m with probability about
    # e^-60, so those values of R1 are left out.
    r1 = np.arange(max(m, n - math.ceil(60 * n / m) - 1), n + 1)
    # the window: ranks r < R1 with (r / R1)^p > theta
    power = min(0.0, max(-700.0, log_theta / p))
    L = (r1 - 1 - np.floor(r1 * math.exp(power) - 1e-12)).astype(np.int64)
    L = np.clip(L, 0, r1 - 1)
    # The number J treated in the window is hypergeometric: m - 1 treated
    # among the R1 - 1 ranks below R1. Only J within 15 standard deviations
    # of its mean (plus 20) carry probability that matters.
    mean = L * (m - 1) / np.maximum(r1 - 1, 1)
    sd = np.sqrt(mean + 1)
    lo = int(max(0, np.min(mean - 15 * sd - 20)))
    hi = int(min(m - 1, np.max(mean + 15 * sd + 20)))
    total_share, total_pairs = 0.0, 0.0
    for start in range(0, len(r1), 2000):
        R1, J = np.meshgrid(r1[start:start + 2000], np.arange(lo, hi + 1), indexing="ij")
        LL = np.broadcast_to(L[start:start + 2000, None], R1.shape)
        log_count = lch(LL, J)
        # ranks above R1 control, R1 treated, a given pattern of J in the
        # window, the other m - 1 - J among the R1 - 1 - L ranks below it
        log_pi = lch(R1 - 1 - LL, m - 1 - J) - lch(n, m)
        # J = m - 1 fixes the whole draw: a collision there is a true tie
        keep = (J < m - 1) & np.isfinite(log_pi) & np.isfinite(log_count)
        share, pairs = summarize(log_count[keep], log_pi[keep], n_draws)
        total_share += share
        total_pairs += pairs
    return total_share, total_pairs


def coincidence_pairs(n, m, zeta, log_err, n_draws=N_DRAWS):
    """Expected pairs of draws whose statistics differ by less than err
    although their visible patterns differ, with the statistic treated as
    normal: (N^2 / 2) * 2 err * density of a difference of two draws at 0.
    Only this term matters when every rank is visible (zeta near 1)."""
    x = (np.arange(1, n + 1) / (n + 1)) ** (zeta - 1)
    sd_t = math.sqrt(m * (n - m) / (n - 1) * np.var(x))
    if sd_t == 0:
        return 0.0
    # the difference of two independent draws has sd sqrt(2) sd_t
    return 0.5 * n_draws ** 2 * 2 * math.exp(log_err) / (math.sqrt(2 * math.pi) * math.sqrt(2) * sd_t)


def digits_needed(fn, n, m, zeta, n_draws=N_DRAWS, target=0.01):
    """Smallest D whose expected number of unresolved pairs is below target."""
    lo, hi = 1, 1
    while pairs_of(fn, n, m, zeta, hi, n_draws) > target:
        lo, hi = hi, hi * 2
        if hi > 10 ** 7:
            return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if pairs_of(fn, n, m, zeta, mid, n_draws) > target:
            lo = mid
        else:
            hi = mid
    return hi


def pairs_of(fn, n, m, zeta, digits, n_draws):
    out = fn(n, m, zeta, digits, n_draws)
    # Error bound of one comparison, in units of the largest transformed
    # rank (fixed) or of the statistic, at most m (floating).
    log_err = math.log(2 * m) - digits * math.log(10)
    scale = 1.0 if fn is fixed_storage else m * ((n / (n + 1)) ** (zeta - 1))
    return out[-1] + coincidence_pairs(n, m, zeta, log_err + math.log(scale), n_draws)


def main():
    n = 100_000
    observed = {(10801.06, 50000): 0, (10801.06, 1000): 0, (10801.06, 100): 67140,
                (23238.89, 50000): 0, (23238.89, 1000): 2543, (23238.89, 100): 89585,
                (50000.0, 50000): 0, (50000.0, 1000): 39271, (50000.0, 100): 97371}
    print("1. Fixed storage, 60 digits, n = N = 100,000: the model against sixty_digits_output.txt")
    print(f"{'zeta':>9} {'m':>6} {'L':>5} {'model share':>12} {'observed':>9} {'model pairs':>12}")
    for (zeta, m), obs in observed.items():
        L, share, pairs = fixed_storage(n, m, zeta, 60)
        print(f"{zeta:>9} {m:>6} {L:>5} {share * N_DRAWS:>12.0f} {obs:>9} {pairs:>12.3g}")

    print()
    print("2. Floating storage, 60 digits, same cells: model share of draws unresolved")
    for (zeta, m) in observed:
        share, pairs = floating_storage(n, m, zeta, 60)
        print(f"{zeta:>9} {m:>6} share {share * N_DRAWS:>8.0f}  pairs {pairs:.3g}")

    print()
    print("3. Digits needed (expected unresolved pairs < 0.01), n = N = 100,000")
    print(f"{'zeta':>9} {'m':>6} {'lambda':>9} {'fixed D':>8} {'floating D':>10}")
    for zeta in (1.01, 11.43, 109.36, 1084.84, 10801.06, 50000.0):
        for m in (2, 10, 100, 1000, 10000, 50000, 99990, 99999):
            lam = (zeta - 1) * n / (m * (n - m))
            dfix = digits_needed(fixed_storage, n, m, zeta)
            dflo = digits_needed(floating_storage, n, m, zeta)
            print(f"{zeta:>9} {m:>6} {lam:>9.3g} {str(dfix):>8} {str(dflo):>10}")


if __name__ == "__main__":
    main()
