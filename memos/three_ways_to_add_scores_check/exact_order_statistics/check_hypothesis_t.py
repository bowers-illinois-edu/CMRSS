"""For each k of hypothesis_t.R, check with decimal full sums that the draw
just below t in the sorted list has a smaller statistic than t and the draw
just above has one at least as large."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_n1e5 as ck  # noqa: E402

for line in open(os.path.join(sys.argv[1], "hypothesis_t.txt")):
    k, count, obs, below, above = line.strip().split(";")
    t = [int(x) for x in obs.split()]
    ok_below = ok_above = True
    if below != "NA":
        s, _ = ck.full_sign(([int(x) for x in below.split()], t, "50000"))
        ok_below = (s == -1)
    if above != "NA":
        s, _ = ck.full_sign(([int(x) for x in above.split()], t, "50000"))
        ok_above = s in (0, 1)
    print(f"k = {k:>6}: count {count}; draw below t is below: {ok_below}; draw above is at or above: {ok_above}")
