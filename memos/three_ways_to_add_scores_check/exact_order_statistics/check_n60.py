"""Counts from test_n60.R against 120-digit arithmetic.

For each zeta and each of the 1770 assignments taken as the observed one,
the count is the number of assignments whose statistic is at least as
large. With 120 digits two statistics count as equal when they differ by
less than 1e-80, as in test_numbers.py; the smallest difference between
statistics that are not equal is printed, and it is far above 1e-80.
"""
import csv
from collections import defaultdict
from decimal import Decimal, getcontext

getcontext().prec = 120
N = 60
EQUAL = Decimal(10) ** -80
path = "memos/three_ways_to_add_scores_check/exact_order_statistics/n60_counts.csv"
rows = list(csv.DictReader(open(path)))
by_zeta = defaultdict(list)
for row in rows:
    by_zeta[row["zeta"]].append(row)
total_wrong = 0
for zeta, group in by_zeta.items():
    power = Decimal(zeta) - 1
    score = {r: (Decimal(r) / Decimal(N + 1)) ** power for r in range(1, N + 1)}
    stat = [score[int(row["low"])] + score[int(row["high"])] for row in group]
    ordered = sorted(stat)
    gaps = [b - a for a, b in zip(ordered, ordered[1:])]
    smallest = min(g for g in gaps if g > EQUAL)
    test = [sum(1 for t in stat if t >= observed - EQUAL) for observed in stat]
    wrong = sum(1 for row, t in zip(group, test) if int(row["at_least"]) != t)
    total_wrong += wrong
    print(f"zeta {zeta:>7}: counts that differ from 120 digits: {wrong} of {len(group)}; "
          f"smallest nonzero gap {float(smallest):.1e}; pairs equal on paper "
          f"{sum(1 for g in gaps if g <= EQUAL)}")
print(f"all {len(rows)}: {total_wrong} differ")
