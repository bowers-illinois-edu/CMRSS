# Report of the mathematical statistician agent, 2026-12-14

The agent's own words, kept as it sent them, so that the record is not
changed.

Storage of any fixed size fails when m or n - m is small beside zeta. An
exact comparison through the ranks only one draw treats agreed with decimal
arithmetic in every test.

Notation: p = zeta - 1 = a/q in lowest terms; N draws; f = m/n;
lambda = (zeta - 1) n / (m (n - m)).

Regions. With D digits counted from the largest transformed rank, only the
top L = D ln(10) n / p ranks change a stored statistic, so draws treating
the same ranks among those L cannot be ordered. About
(N^2/2)(f^2 + (1-f)^2)^L pairs collide. This count (regions.py) predicted
39,051 and 97,314 unresolved draws where sixty_digits.py found 39,271 and
97,371. It was within 1 percent in all five cells with failures and gave 0
in the four without. Under 0.01 expected collisions needs about
lambda log10(N^2/0.02)/2 digits: at zeta = 50000, n = N = 100,000, 2,930
for m = 100, 297 for m = 1,000, 33 for m = 10,000, 250,001 for m = n - 1.
Digits relative to each statistic fail the same way, through draws sharing
their highest treated ranks: 2,124 and 239 digits for m = 100 and 1,000. A
simulation (floating_sixty.py) came within 0.3 percent of that model.

Method (exact_order.R). Two draws are compared through the ranks only one
treats, since shared ranks add equally to both. Call those sets A and B,
and d their largest rank.
1. If A's ranks, sorted, each exceed B's in the same place and A has at
   least as many, A's draw is larger. If d <= zeta, the side holding d is
   larger: the sum of j^p over j < d is below d^(p+1)/(p+1) <= d^p.
2. Otherwise the difference of the sums of (r/d)^p is enclosed by
   whole-number arithmetic alone: integer Newton roots with an exact final
   check, then powers by squaring, rounded down for the lower bound and up
   for the upper. An interval excluding 0 gives the sign.
3. Otherwise write r = w u^q, w free of q-th powers. By Besicovitch (1940,
   Theorem 2, p. 4; Corollary 1, p. 6), the sums are equal exactly when the
   sums of u^a agree within every w. If unequal, the binary digits double.
   The interval narrows like (|A| + |B|) 2^-digits, so this ends.
Sorting proposes an order in doubles, then certifies all N - 1 neighbours
by this comparison. A list whose neighbours never decrease is sorted, ties
adjacent, so tail counts are exact. Each t is a rank set. Binary search
takes about 17 comparisons.

Edge cases. Rule 1 settles m = 1 and m = n - 1. Distinct sets tie only when
q <= log2 n. At zeta = 1.01 no rank is negligible, so a comparison needs
about 2m terms. Unequal m works with scale = FALSE. With scale = TRUE all n
ranks enter. At whole zeta, 0.2.24 stores r^(zeta - 1) exactly, about 21 GB
at n = 100,000 and zeta = 50000. The comparison covers q = 1.

Tests, all agreeing. n = 60, m = 2, eight zetas: 14,160 counts (14 ties)
equal 120-digit counts. zeta = 2.5: a tie over two roots found, a near miss
not. n = N = 100,000, m = 100 and 1,000, zeta = 50000 and 23238.89: decimal
full sums agree on 10,000 sampled neighbours, 6,000 inseparable at 60 fixed
digits, needing up to 1,920 decimal digits. Sorting took 32 to 131 seconds.
Counts at min_stat() t for five k agree. zeta = 1.01, n = 200, m = 100:
2,999 neighbours. Unequal m: 900 pairs, whole zeta only.

Not shown. The prototype keeps every draw's ranks (400 MB at m = 1,000). No
run passed 128 binary digits. The repair step never ran. The regions are
approximations checked in eleven cells.

Recommendation. Store sums of whole numbers from the top at 128 binary
digits. Those separate neighbours when lambda is below about 6. Send the
rest, and each t, to this comparison. When m > n/2 compare control ranks.
Keep each draw's top 64 ranks and each chunk's random-number state, so a
draw can be redrawn. Not built.
