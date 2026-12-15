# Third route: scores (r/(n+1))^(zeta-1) in 200-digit decimal arithmetic.
# Two statistics count as equal when they differ by less than 1e-150.
from decimal import Decimal, getcontext
from itertools import combinations
getcontext().prec = 200
TOL = Decimal(10) ** -150

def scores(n, zeta):
    e = Decimal(zeta) - 1
    return [None] + [(Decimal(r) / Decimal(n + 1)) ** e for r in range(1, n + 1)]

def stats(n, m, zeta):
    s = scores(n, zeta)
    sets = list(combinations(range(1, n + 1), m))
    return sets, [sum(s[r] for r in S) for S in sets], s

def count_at_least(vals, t):
    return sum(1 for v in vals if v > t - TOL)

n = 60
for zeta, obs in [("15.501", (11, 60)), ("29.5", (11, 60)), ("1.5", (1, 36)), ("1.5", (4, 25)), ("1.5", (9, 16)), ("8.128", (2, 60)), ("8.128", (3, 60))]:
    sets, vals, s = stats(n, 2, zeta)
    t = sum(s[r] for r in obs)
    print("zeta", zeta, "treated ranks", obs, "count T >= t:", count_at_least(vals, t), "of", len(vals))

# Combined test at 1.503 and 15.501, treated ranks 11 and 60.
counts = []
obs_counts = []
for zeta in ["1.503", "15.501"]:
    sets, vals, s = stats(n, 2, zeta)
    srt = sorted(vals)
    import bisect
    # count of draws at least as large as each draw (no ties expected; check)
    c = [count_at_least(vals, v) for v in vals]
    counts.append(c)
    obs_counts.append(count_at_least(vals, s[11] + s[60]))
mins = [min(a, b) for a, b in zip(*counts)]
print("combined count:", sum(1 for x in mins if x <= min(obs_counts)), "observed counts", obs_counts)
