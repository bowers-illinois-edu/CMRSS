"""Test (a): compare the counts of test_a.R with counts from 120-digit
arithmetic, computed as test_numbers.py computes them.

For each degree and each of the 1770 assignments, the count is the number of
assignments whose statistic is at least as large. Two statistics count as
equal when they differ by less than 1e-80; test_numbers.py prints the
smallest difference between unequal statistics, which is far above 1e-80.

Run from this folder after test_a.R:
    python3 check_a.py
"""
import csv
from collections import defaultdict
from decimal import Decimal, getcontext

getcontext().prec = 120
N = 60
EQUAL = Decimal(10) ** -80

with open("test_a_counts.csv") as f:
    rows = list(csv.DictReader(f))
by_degree = defaultdict(list)
for row in rows:
    by_degree[row["degree"]].append(row)

total = {"by_order": [0, 0], "by_query": [0, 0]}
for degree, group in by_degree.items():
    power = Decimal(degree) - 1
    score = {r: (Decimal(r) / Decimal(N + 1)) ** power for r in range(1, N + 1)}
    stat = [score[int(row["low"])] + score[int(row["high"])] for row in group]
    ordered = sorted(stat)
    test = []
    # Count with a sorted list: the number of statistics >= observed - EQUAL.
    import bisect
    for observed in stat:
        test.append(len(ordered) - bisect.bisect_left(ordered, observed - EQUAL))
    line = f"degree {degree:>7}"
    for way in ("by_order", "by_query"):
        below = sum(1 for row, t in zip(group, test) if int(row[way]) < t)
        above = sum(1 for row, t in zip(group, test) if int(row[way]) > t)
        total[way][0] += below
        total[way][1] += above
        line += f"   {way}: below {below}, above {above}"
    print(line)

print(f"all {len(rows)} cases")
for way in ("by_order", "by_query"):
    print(f"    {way}: below the 120-digit count in {total[way][0]}, "
          f"above in {total[way][1]}")
