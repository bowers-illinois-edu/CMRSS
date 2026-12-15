"""The number that the test gives, by 120-digit arithmetic, against each way.

Reads every_assignment.csv, which every_assignment.R writes. For each degree
and each of the 1770 assignments taken as the observed one, the test's number
is the number of assignments whose statistic is at least as large. Two
statistics count as equal when they differ by less than 1e-80. The smallest
difference between two statistics that are not equal by hand is printed for
each degree, and it is far above 1e-80.
"""
import csv
from collections import defaultdict
from decimal import Decimal, getcontext

getcontext().prec = 120
N = 60
EQUAL = Decimal(10) ** -80
WAYS = ["tolerance_1e9", "whole_numbers", "stored_fractions",
        "small_tolerance", "unshared_ranks", "whole_roots"]

with open("memos/three_ways_to_add_scores_check/every_assignment.csv") as f:
    rows = list(csv.DictReader(f))
by_degree = defaultdict(list)
for row in rows:
    by_degree[row["degree"]].append(row)

total = {way: [0, 0] for way in WAYS}
for degree, group in by_degree.items():
    power = Decimal(degree) - 1
    score = {r: (Decimal(r) / Decimal(N + 1)) ** power for r in range(1, N + 1)}
    stat = [score[int(row["low"])] + score[int(row["high"])] for row in group]
    ordered = sorted(stat)
    gaps = [b - a for a, b in zip(ordered, ordered[1:])]
    print(f"degree {degree}: smallest difference between unequal statistics "
          f"{float(min(g for g in gaps if g > EQUAL)):.1e}")
    test = [sum(1 for t in stat if t >= observed - EQUAL) for observed in stat]
    for way in WAYS:
        below = sum(1 for row, t in zip(group, test) if int(row[way]) < t)
        above = sum(1 for row, t in zip(group, test) if int(row[way]) > t)
        total[way][0] += below
        total[way][1] += above
        print(f"    {way:17s} below the test's number in {below:4d}, above in {above:4d}")

print(f"all {len(rows)} comparisons")
for way in WAYS:
    print(f"    {way:17s} below the test's number in {total[way][0]:4d}, "
          f"above in {total[way][1]:4d}")
