"""Recompute every sign of stress_doubling.R with decimal full sums."""
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_n1e5 as ck  # noqa: E402

result = Counter()
deepest = 0
for line in open(os.path.join(sys.argv[1], "stress.txt")):
    zeta, a, b, sign = line.strip().split(";")
    ck.N_UNITS = 100000 if float(zeta) > 1000 else 20000
    s, dg = ck.full_sign(([int(x) for x in a.split()], [int(x) for x in b.split()], zeta))
    result[(zeta, s == int(sign))] += 1
    deepest = max(deepest, dg)
for (zeta, ok), count in sorted(result.items()):
    print(f"zeta {zeta}: {'agree' if ok else 'DISAGREE'} {count}")
print(f"most digits needed {deepest}")
