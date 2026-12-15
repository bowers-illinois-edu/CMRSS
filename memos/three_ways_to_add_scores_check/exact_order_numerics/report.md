# Report of the numerical analyst agent, 2026-12-14

The agent's own words, kept as it sent them, so that the record is not
changed.

Keys in doubles with a proven error bound, plus whole-number tie-breaks,
order every tested pair as on paper. Here e = zeta - 1 = a/q.

Design. Each draw gets a key, the log of its sum: e log(r1/n) + log(1 + sum
over its other treated ranks of (r/r1)^e), r1 its top rank, in doubles, with
an error bound computed from its terms. The bound is derived for log, log1p
and exp within 2 units in the last place, times 50. Unlike 60 digits of the
largest score, a log keeps relative precision for tiny sums. order() sorts
the keys once. The list is cut into pieces wherever every key before a cut
is certainly below every key after it. Within a piece, top ranks that all
members share cancel exactly. They are dropped and the rest keyed again.
Draws that keys cannot separate are compared pairwise with whole numbers:
shared ranks dropped, then bounds on 2^128 (r/n)^e, then the exact t_r of
r^(a/q) = t_r k_r^(1/q) totalled by k_r. Equal totals for every k_r is
equality on paper (Besicovitch). Where t_r is too large: bounds on
2^P (r/R)^e with P doubling, after arithmetic modulo three primes rules out
a tie. A tie is declared only for identical sets or equal totals.

Storage (no switch on m): each draw keeps its 32 largest ranks, its keys,
and the generator state before its chunk of 1000, to redraw a chunk (0.03 s
at m = 100, 2.8 s at m = 50,000). For m > n/2 it keeps control units and
reverses the order. The result is grp, one whole number per draw, equal
exactly when statistics are equal on paper. Tail counts are tabulate(grp).
For an observed statistic, findInterval on the sorted keys leaves a few
overlapping draws, compared exactly by binary search over their known
order. Rcpp is needed, if anywhere, only for keys at large m.

(a) All 14,160 counts, by both routes, equal the 120-digit counts.
Whole-number totals found 28 ties at zeta = 1.5.

(b) Six cases (m = 100, 1,000; three zeta; 100,000 draws): all statistics
distinct. check_b.py (Python decimal, separate code) proved all 599,994
neighbouring pairs, hence every pair. It proved counts for 12,000 observed
statistics, half copies of a draw or one rank away. It rejects 96,658
neighbouring pairs of the 60-digit order (m = 100, zeta = 50000). Keeping 32
ranks gave identical orders and counts. Recomputed in decimal, 24,000 keys
were off by at most 0.005 of their bounds. Sampled decimal checks at m = 1,
100, 1,000, 99,900 (13 to 16 zeta) and 50,000 (three zeta, 4,000 draws):
61 of 61 passed.

(c) One M3 Max core, m = 1,000, 100,000 draws: drawing plus keys at three
zeta 16 s; sort and settle 0.9 to 6.6 s per zeta; 0.3 to 1.2 ms per observed
statistic; peak memory 2.1 GB keeping every rank, 0.5 GB keeping 32. With 32
ranks, observed statistics equal or next to a draw force redraws: 2,000
statistics, 1,000 of them such, took 67 s at the first zeta, then 1 s. At
m = 50,000 drawing plus keys took 8 ms per draw for three zeta
(extrapolated: 13 minutes for 100,000 draws), and each statistic next to a
draw needs a 2.8 s redraw.

Not shown: n = 10^6 (argued only); the modulo-prime route beyond two
constructed ties; m = 50,000 at 100,000 draws.

Recommendation: adopt this design behind null_stats_cre(), with gmp and 32
ranks per draw.
