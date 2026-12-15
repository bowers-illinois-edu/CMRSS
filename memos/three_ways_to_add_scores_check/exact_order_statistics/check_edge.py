"""Check every neighbour of edge case 4 of edge_cases.R (zeta = 1.01,
n = 200, m = 100, 3000 draws) with full sums in decimal arithmetic, using
full_sign() from check_n1e5.py with n = 200."""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_n1e5 as ck  # noqa: E402

ck.N_UNITS = 200
scratch = sys.argv[1]
draws = np.fromfile(os.path.join(scratch, "edge_z101.bin"), dtype=np.int32).reshape(3000, 100)
rows = list(csv.DictReader(open(os.path.join(scratch, "edge_z101_order.csv"))))
order = [int(r["draw"]) - 1 for r in rows]
sign = [None if r["sign_vs_previous"] == "NA" else int(float(r["sign_vs_previous"])) for r in rows]
agree = 0
deepest = 0
for i in range(1, len(order)):
    s, dg = ck.full_sign((list(draws[order[i]]), list(draws[order[i - 1]]), "1.01"))
    agree += (s == sign[i])
    deepest = max(deepest, dg)
print(f"zeta 1.01, n = 200, m = 100: decimal agrees on {agree} of {len(order) - 1} neighbours; "
      f"most digits needed {deepest}")
