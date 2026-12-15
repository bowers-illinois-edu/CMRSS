# Reports of two simulated experts, 2026-12-13

Claude asked two agents for ways to add polynomial scores when the degree is
not a whole number, beyond the five in
`memos/summary_degrees_that_are_not_whole_numbers.qmd`. One answered as a
mathematical statistician and one as a numerical analyst. Neither saw the
other's answer. Their numbering of the earlier ways is: (0) CMRSS 0.2.24
with the tolerance 1e-9, (1) whole numbers from dividing by
`.Machine$double.eps`, (2) exact sums of the rounded scores, (3) R's `+`
with the small tolerance, (4) comparing on the ranks not shared.

Claude reran the numerical analyst's prototype, which is now
`whole_roots.R` in this folder, on all 14,160 comparisons of
`every_assignment.R`. It gave the count on paper in every one. Claude did
not check the statements that the agents themselves mark as recalled or
unchecked, and did not rerun their timings.

## The mathematical statistician

1. What "correct" means

A rank-sum test rejects a true hypothesis no more often than its level for any scores that are fixed before the data are seen and never decrease with rank. So (1) and (2) are such tests for their own scores, and (0) and (3) only count too many, so their p is too large. "Too few" means "differs from the paper's formula," not "rejects too often." But R's power function may differ in the last bit across machines, and at the rule's top degree n/2 R stores the lowest scores as exactly 0: 2 of them at n = 300, 224 at n = 1000.

Mechanism (a) cannot occur at the rule's degrees. Write degree - 1 = p/q in lowest terms. Two treated sets can tie on paper only if two ranks have a ratio that is the q-th power of a fraction (recalled from Besicovitch 1940, not checked). The rule's degrees are unrounded doubles, so q is huge except at n/2, where each power exceeds the sum of all smaller ones. So there a tolerance only adds wrong ties.

Whole-number degrees meet the rule from degree 2 up and not below. The correlation of two polynomial rank sums is 2 sqrt(AB)/(A+B), with A = 2d - 1 at one degree and B at the other. Ratio 2.24 gives 0.924. For n = 233 the grid 2, 3, 6, 12, 26, 57, 116 keeps every ratio at most 2.24. From 1.01 to 2 the ratio is 3/1.02 = 2.94 and the correlation is 0.87.

2. New approaches

(5) The whole-number grid above. Ties on paper are counted exactly and absorption cannot occur. It needs one changed function. It has no degree below 2.

(6) The product of the treated ranks, a whole number. It orders assignments as the score log(r) does, the limit of the polynomial score as the degree falls to 1. Neither mechanism occurs. It needs code that multiplies. Its correlation with degree 2 is 0.88, so it does not close the gap.

(7) Whole-number scores for rounded degrees. Round the degree to hundredths, so degree - 1 = p/100. Give rank r the whole part of 2^128 r^(p/100), found exactly with gmp, and add these with the existing whole-number code. Every machine gets the same numbers. Absorption cannot occur, because each score is rounded by less than 1 and the smallest is 2^128. At 1.01 and 1.51 no ties exist on paper. It needs one function. It still rounds, but when no null sum is within m of the observed sum, the count is the paper's.

3. Ranking: (5) with (7) below degree 2, (7) alone, (2), (3), (6), (4), (1), (0). With three or more treated units, absorption can occur among unshared ranks, so (4) is not exact in general. I recommend the grid from 2 up with (7) at 1.01 and 1.51. The grid needs no new arithmetic and no tolerance, and 1.01, 1.51, 2 have ratios 1.98 and 1.49.

## The numerical analyst

Recommendation (prototyped; right in all 14,160 comparisons).

Read the degree as a declared fraction, 1.503 = 1503/1000, so the power is
a/q (503/1000). Drop the division by n + 1, which changes no comparison.
Factor each rank: r^(a/q) = t * k^(1/q), with t and k whole and k holding no
q-th power. Compute floor(2^G * k^(1/q)) once per distinct k, by
whole-number root finding, and define the score as t times that. Ranks
sharing k share one rounded root, so sums equal on paper are the same whole
number (1 + 6 = 2 + 5 = 3 + 4, and 2 * sqrt(2) + 3 * sqrt(2) = sqrt(2) +
4 * sqrt(2)). G = 128 + (a/q) * log2(n) + log2(m) keeps 128 bits below the
smallest score, so nothing is absorbed. No pow(), so every machine agrees.
It keeps sort-and-search.

Test bed: too few 0, too many 0. Rows: 15.501 {11,60} 55; 29.5 {11,60} 49;
1.5 {1,36} 1600; 1.5 {4,25} 1600; also 1.5 {2,32} and {8,18} both 1590
(truth 1590). The smallest gap between unequal statistics exceeded the
rounding bound (m times the largest t) by a factor of at least 2^100 at
every degree, so the order is proven there, not only matched.

Measured at n = 233, m = 164: scores 10.7 s at q = 1000 (interval halving;
Newton would be faster), 2.4 s at degree 116.5; largest score 1,954 bits;
100,000 sums 33.6 s in an R loop over gmp; gmp has no sort, hex strings
sorted in 3.9 s. R/whole_sums.R already sorts and searches RIQITE whole
numbers; I did not check that RIQITE accepts gmp input or 2,000-bit numbers.

Limits. By arithmetic, not measurement: n = 100,000 at degree n/2 needs over
a million bits per score, so cap the degree or fall back there. If the
degree is the stored double, q is near 2^52 and whole-number roots are
infeasible. Your (1), (2), (3) already agree at n = 233, so only small
experiments change.

Can any finite-precision method decide ties on paper? Finite precision can
prove two sums unequal and can never prove them equal. Equality needs the
symbolic form above. It rests on a theorem I recall as Besicovitch (1940),
citation unchecked: q-th roots of distinct whole numbers free of q-th powers
satisfy no linear relation with fraction coefficients. Then two statistics
tie on paper exactly when their t-sums match for every k. Consequence: when
q > log2(n) every rank has its own k, so different rank sets never tie; ties
need q = 2, 4, 5, 8. For an irrational degree no method is known, and such
ties exist ({3,10} and {5,9} tie at one degree between 1 and 2), but no
stored or decimal degree is irrational.

Other approaches.

- Doubles with tolerance (3) as a first pass, exact comparison only for
  statistics inside the tolerance: fastest, same answers, but needs the
  assignments (3 MB as bits at n = 233).
- High-precision scores (MPFR) without shared roots: fixes absorption; ties
  still need a tolerance, about m units at 2^-G; needs a system library.
- Raising to q-th powers: fails, because a sum of m roots needs on the order
  of q^m steps.
- Double-double (two doubles, 106 bits): scores span 900 bits, so absorption
  remains.
- r^(d-1) from r: removes only the division's rounding.

Ranking: recommendation; first-pass-plus-exact; (4); MPFR with tolerance;
(3); (2); (1); (0).

Decision needed: is 1.503 the fraction 1503/1000 or the stored double?
