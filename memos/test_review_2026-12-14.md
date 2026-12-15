# Review of the tests for polynomial scores in completely randomized experiments and for the default values of zeta

Reviewer: independent, 2026-12-14. Branch whole-number-polynomial with the
uncommitted working tree. I edited no file in the repository. My scripts
and their output are in
/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/review/.

## Summary

No test fails today. With NOT_CRAN=true I ran
test-whole-number-polynomial-cre.R (13 tests, 0 failing, 0 skipped),
test-cmrss-default-degrees.R (24, 0 failing), and test-cmrss.R (21, 0
failing). Without NOT_CRAN the two tests at lines 159 and 184 of the first
file are skipped.

The most serious finding is about the default values of zeta and not about
rounding (section 2.1). Under slide 7's rule cmrss() takes the lowest zeta
from the share b of the observed outcomes at the lowest value. When some
unit has an effect, b depends on the assignment. I found a true hypothesis,
with 10 units and every assignment listed, under which the default test has
P(p <= 37/252) = 38/252. With either set of zeta fixed in advance no t has
P(p <= t) > t. No test covers this: the size test at line 489 of
test-cmrss-default-degrees.R has untied outcomes and no effects.

For rounding (Part 1), the tests of the p-value at one zeta with fewer than
half the units treated are strong. The expected values 55, 49, 1600, and 91
are right: I got each of them again from 200-digit decimal arithmetic in
Python, which uses neither the gmp package nor the reference's method. The
reference helper is sound. In my own runs CMRSS as it stands returned the
p-value on paper in every case of Part 1, so there I found gaps in the
tests and no wrong p-value.

The requirement "not too high and not too low" is not yet stated for four
situations. In each of the first two I put a wrong function into a loaded
copy of CMRSS. None of the 13 tests failed. None failed in nine other
test files either.

1. More than half the units are treated. No test has the combined test, an
   observed statistic that ties a null statistic, or assignments that CMRSS
   draws in that situation. The paper's teacher data have 164 treated of
   233.
2. Two statistics differ on paper by less than R's sums can show. No test
   has such a pair, so no test fails when CMRSS merges them.
3. A tie on paper that R's sums break. The tie test at zeta = 1.5 uses
   three pairs whose sums R happens to compute as equal, so it does not
   fail for R's sums compared with >= and no tolerance.
4. More than 64 units in the smaller group together with more than 25
   million stored ranks. CMRSS then keeps only the top ranks of each
   assignment. No test reaches that code. The birth-month analysis of the
   vignette memo does: 52,000 treated of 104,000 with 1,000 assignments is
   52 million ranks.

For the default values of zeta, every number I traced to the deck matches
it. The deck and HANDOFF.md do not disagree on any number that the tests
use. Besides section 2.1, two things need Jake's attention. Every test uses
set = "treat" while cmrss() defaults to set = "all", and ?cmrss describes
the share b for control units as settled. And five expected values rest on
the test writer's readings and not on a recorded decision.

## Part 1. tests/testthat/test-whole-number-polynomial-cre.R

### 1.1 More than half the units treated: three untested routes (verified)

What the test claims. Line 240, "the swap of treatment and control, and
more treated than control units, give the p-value on paper". It has 295
treated of 300, one zeta (150.5), and 2000 listed assignments.

What I found. When m > n/2 CMRSS keeps the control ranks of each assignment
and reverses the order (R/exact_store.R lines 9 to 12). Three functions
have a separate branch for that case. I counted calls while the 13 tests
ran (mutate.R with the argument "count"). CMRSS built its store of
assignments 382 times, 2 of them with m > n/2. Neither of those 2 had more
than one zeta. Neither drew its own assignments. exact_tail_shares(),
which gives the combined test each null statistic's share, ran 5 times and
never with m > n/2.

With either of two wrong versions, none of the 13 tests failed (mutate.R,
then mutant_effect.R).

- In exact_share_at_least() (R/exact_query.R line 128) I changed
  strict = TRUE to strict = FALSE. CMRSS then leaves out the assignments
  whose statistic equals the observed one, so the p-value is too low. None
  of the 13 tests failed. With 12 units, 10 treated, the control units at ranks 3
  and 12, every assignment listed, and zeta = 1.5, the wrong version
  returns 39/66 where the p-value on paper is 40/66.
- I replaced the m > n/2 branch of exact_tail_shares() (R/exact_query.R
  line 138) with the formula of the other branch. None of the 13 tests failed. With
  200 units, 190 treated, zeta = 1.5 and 50.5, and 1000 assignments drawn
  from set.seed(12), the wrong version returns 67/1000 where the reference
  gives 66/1000.

With either wrong version, no test failed in test-whole-number-cre.R,
test-whole-number-cre-unchanged.R, test-cmrss.R,
test-cmrss-default-degrees.R, test-CMRSS_CRE.R, test-pval-cre.R,
test-tied-null-draws.R, test-readme-examples.R, and
test-comparison_methods.R.

The test at line 240 does not fail for the first wrong version because its 2000
assignments are random draws. The observed assignment is not among them, so
no null statistic equals the observed one.

I tried a third wrong version. In exact_sets_from_indices()
(R/exact_store.R line 143) I left the control ranks of each drawn
assignment in increasing order where the rest of the code expects
decreasing order. No test failed in any of the ten files. With 300 units,
210 treated, and 1500 drawn assignments, that version stops with an R error
at zeta = 150 and returns the reference's counts at zeta = 1.01 and 75.5
(setsflip.R). So it shows only what the counts above show: no test has
CMRSS draw assignments with m > n/2.

What I checked myself. CMRSS as it stands agrees with the reference in
probes.R: n = 12 with 10 treated, every assignment listed, at zeta = 1.5,
2.5, and 6 and combined (counts 40, 48, 57, combined 46, and two more
observed assignments), and n = 200 with 190 treated and drawn assignments
(70 and 66 of 1000).

Tests to add. (a) Every assignment listed with m > n/2, so that the
observed statistic ties at least itself, for example 60 units with 58
treated. (b) comb_p_val_cre() with m > n/2, listed and drawn.

### 1.2 Two statistics that differ on paper by less than R's sums show (verified)

What the tests claim. The header (lines 21 to 37) says the p-value is the
one on paper at each zeta. The tests at lines 64, 101, and 159 use pairs of
statistics that share their top ranks. After the shared ranks cancel, the
rest differ by a large factor.

What I found. R/exact_compare.R compares two sums in four steps. The call
counts over the 13 tests were these.

- exact_cheap_rule() returned a sign 416 times, every time from its first
  rule: each rank of A exceeds the rank of B in the same place.
- It returned a sign from its second rule, for a top rank d <= zeta, 0
  times.
- The whole-number step for whole zeta (gmp sums of r^a) ran 0 times.
- exact_sign_bits() ran 14 times. All 14 were ties on paper at zeta = 1.5.
  It never returned 1 or -1. It never doubled its digits.
- exact_tie_on_paper() returned TRUE 14 times and FALSE 0 times.
- exact_insertion(), which orders null statistics that the keys cannot
  separate, ran 0 times.

So no test contains two statistics that differ on paper and that the keys
(logs of sums, which R rounds to about 16 digits) cannot separate. I made exact_sign_disjoint()
return 0, a tie, whenever the keys could not decide. None of the 13 tests failed.
None failed in the nine other files. I also made exact_tie_on_paper() return
TRUE always. Again none of the 13 failed.

A pair that fills the gap. The sets {0, 5, 6, 16, 17, 22} and
{1, 2, 10, 12, 20, 21} have equal sums of first to fifth powers. Add N to
each element to get ranks. With N = 5000, n = 5030, and zeta = 1.5, write
T_A and T_B for the two statistics. In 120-digit decimal arithmetic
T_A - T_B = -7.8e-19. R's two sums are equal (difference 0). So with
Z.perm holding only these two assignments and the second observed, the
p-value on paper is 1/2. CMRSS returns 1/2 and so does the reference
(probes.R). The version that merges returns 2/2 (mutant_effect.R). With
N = 1000 and zeta = 1.5 the difference is -1.15e-14.

### 1.3 The tie test does not fail for R's sums with no tolerance (verified)

What the test claims. Line 87, "statistics that are equal on paper stay
tied at degree 1.5". Its comment (lines 91 to 93) says: "the sums of the
rounded scores differ by about 5.6e-17. A comparison with no tolerance
would return 1599/1770 or 1598/1770."

What I found. That comment is false for R's sums. In R,

    s <- (1:60 / 61)^0.5
    (s[1] + s[36]) - (s[4] + s[25])   # 0
    (s[1] + s[36]) - (s[9] + s[16])   # 0
    st <- combn(60, 2, function(u) { sum(s[u]) })
    sum(st >= s[4] + s[25])           # 1600

R's three sums are equal, although the stored scores added
without rounding are not. I sent polynomial scores back to R's sums and set
the tolerance of R/ties.R to 0. The tie test did not fail. So this test does not
fail for the simplest way to break a tie. It does fail when CMRSS uses
its keys without their error bounds (exact_safety set to 0 or to 0.001),
which is how code that computes with more digits than R's sums, but still rounds, would break the tie.

The test also covers one shape of tie: two treated units, ranks that are
perfect squares, zeta - 1 = 1/2. And no test has a tie on paper among the
null statistics of a combined test.

A tie that R's sums do break. 1 + 12^3 = 9^3 + 10^3, so at zeta = 2.5 the
units of ranks 1 and 144 give the same statistic as ranks 81 and 100. With
150 units and every assignment of two treated units listed, the count on
paper is 4189 of 11175 with either pair observed. The reference and CMRSS
as it stands both return 4189 for each pair (claims.R, setsflip.R). R's sums with >= give 4189 for ranks 1 and 144 and 4188 for ranks
81 and 100 (claims.R).

What I checked myself. CMRSS and the reference both return a tie for
{2, 32} against {8, 18} at 1.5, {2, 72} against {8, 50} at 1.5,
{1, 36, 8, 50} against {4, 25, 2, 72} at 1.5, {1, 144} against {81, 100} at
2.5, {1, 256} against {16, 81} at 1.25, and {1, 1024} against {32, 243} at
1.2. Both return "larger" for {1, 256} against {16, 81} at 1.75. A combined
test at zeta = 1.5 and 20 with 40 units and ranks 4 and 25 treated gives
570/780 from both.

### 1.4 The store that keeps only the top ranks of each assignment (verified that no test reaches it)

What I read. R/exact_store.R line 48: CMRSS keeps whole sets while (units
in the smaller group) x (assignments) is at most 2.5e7. Beyond that it
keeps the top K ranks, K at least 64. It then rebuilds a whole set from
Z.perm, or by drawing the chunk again from a saved state of the random
number generator. In the 13 tests the smaller group has at most 5 units.
The counts for the rebuilding code, for the comparison that allows for the
missing ranks, and for the keys with m_total > m were all 0.

What I checked myself (truncated2.R, truncated3.R). I lowered
exact_store_budget to 100 in a loaded copy, so that K = 64. With 300 units
and 150 or 210 treated, I compared CMRSS with the reference for single and
combined p-values at zeta = (1.5, 150), (1.01, 75.5), and (2.5, 20.25). I
used 1500 drawn assignments with the observed assignment equal to draw
1200. I also used a Z.perm of 405 columns in which three columns repeat one
assignment and three differ from it only below the top 64 ranks. Every
count agreed with the reference (for example 1067 and 99, 278 and 273, 294
and 364). CMRSS rebuilt whole sets 5 to 18 times in each case. The next
runif() after each call was the same as with the full budget, so after
drawing a chunk again CMRSS leaves the generator where the same code
leaves it when it keeps whole sets. I did not compare with 0.2.24 itself. My runs did not
reach the keys with m_total > m.

A test can reach this code with testthat::local_mocked_bindings() on
exact_store_budget.

### 1.5 What the reference shares with CMRSS (read, with my own checks)

The helper (helper-polynomial-reference.R) shares no code with CMRSS. It
does share the method: zeta - 1 = a/q, whole-number q-th roots, and
Besicovitch's theorem for ties. Two things limit that dependence. The
helper stops with an error when its stored sums cannot order a pair, so it
returns no order that it has not checked. And four expected values have a second derivation.

- 55 at zeta = 15.501: the test's comment derives it by hand. I
  rederived it. With p = 14.501, the 49 assignments with rank 60 and a
  second rank of 11 or more have T >= t. Without rank 60, T >= t for
  (59,58), (59,57), (59,56), (59,55), (59,54), and (58,57). The closest is
  (59,54): (59/60)^p + (54/60)^p = 0.7837 + 0.2170 = 1.0007 against
  1 + 2e-11.
- 49, 1600 (three pairs), and 91: third_route.py, 200-digit decimals, two
  statistics equal when within 1e-150. It returns 55, 49, 1600, 1600, 1600,
  and 91, with observed counts 770 and 55 at the two degrees of the
  combined test. It also returns 91 and 90 at zeta = 8.128 for ranks (2,60)
  and (3,60), where 0.2.24's arithmetic returns 92 and 92.
- 400 at n = 1200: by the argument in the comment, T >= t exactly when
  r >= 400.

The error bound in the helper is right as I read it. A stored root is
floor(2^G k^(1/q)), so a stored score is short of 2^G r^(a/q) by less than
its t. A difference of two stored sums is then within the sum of the t of
both sides of the difference on paper. ref_whole_root() returned x with
x^q <= N < (x+1)^q in every trial I ran (claims.R). I did not
open Besicovitch's paper, so I did not confirm "Corollary 1 on p. 6". The
result itself, that q-th roots of distinct whole numbers free of q-th
powers are linearly independent over the rationals, is standard.

ref_treated_ranks() repeats the steps of treated_ranks_under_hypothesis()
in R/whole_sums.R. So the tests at lines 219, 240, and 275 check the order
of the statistics for k < n and c != 0. They do not check which treated
units the hypothesis exempts. One case by hand: 300 units, treated ranks
40, 120, 250, 290, 300, k = 297. The three largest treated outcomes take
ranks 1, 2, 3 and the other two move to 43 and 123. ref_treated_ranks()
returns 43, 123, 1, 2, 3.

The comments' claims about 0.2.24 hold. With polynomial scores sent to R's
sums and the 1e-9 rule, I got 65 at 15.501, 59 at 29.5, 109 for the
combined test, 799 of 799 at 599.5, and a confidence limit of -3.99 where
the code now gives 1.01 (claims.R). Under that arithmetic 10 of the 13
tests fail. The three that do not fail are the tie test, the test of one treated
unit, and the test of the error for more than three decimals.

### 1.6 The test of one treated unit shows no rounding requirement (verified)

Line 264. With 500 units, zeta = 250.5, and the treated unit at rank 497,
0.2.24's arithmetic also returns 4/500. With the treated unit at rank 3 the
p-value on paper is 498/500 and 0.2.24's arithmetic returns 500/500. The
test would state the requirement with a low rank.

### 1.7 Smaller points (read)

- Line 275, the confidence limit. limits[2] is the limit for k = n and it
  lies on the grid of tol (1.01). The counts on paper are 113 at the limit
  and 55 one step below, against alpha x 1770 = 60.18. The test is right.
  limits[1], for k = n - 1, is -Inf and is not checked.
- Line 120, std and scale. The requirement is right. The new code ignores
  std and scale for these scores, so the test matters only if CMRSS returns to R's
  sums, under which it fails.
- Supplied scores. No test in this file uses them. The test at
  test-whole-number-cre-unchanged.R line 102 is titled "scores that a user
  supplies as fractions keep the tolerance". Its comment says CMRSS cannot
  turn such scores into whole numbers. R/whole_sums.R line 106 now reads
  them as 15-digit decimals, Jake's decision of 2026-12-14. The expected
  4/45 holds under both, so the test does not show which one CMRSS does.
- Not tested in this file: zeta below 1, a supplied stat.null, a Z.perm
  with unequal numbers of treated units, and stratified experiments. The
  header says the last. With the new default a stratum's highest zeta is
  its size. pval_comb_block() still adds R's rounded scores with the 1e-9
  rule.

## Part 2. tests/testthat/test-cmrss-default-degrees.R and the diff of test-cmrss.R

### 2.1 The set of zeta now depends on the assignment: no test of size covers that (verified in one case)

What the test claims. Line 489: with every assignment listed and no
effects, the default combined test rejects at level t at most a share t of
the time. It uses 8 untied outcomes.

What I found. With no ties, b = 0 for every assignment, so the set is
fixed. The test then holds for any fixed set of zeta. It checks that CMRSS
computes the observed share and the null shares in one way. It does not
check the rule of slide 7.

Under slide 7's rule cmrss() computes b from the observed outcomes
(R/cmrss.R line 118). When some unit has an effect, the observed outcomes
depend on Z, so the set depends on Z. The usual argument needs a fixed set.
Under H_{n,0} every observed treated outcome is at most that unit's control
outcome, so t(Z, Y) <= t(Z, Y(0)) at every zeta and the combined p-value at
Y is at least the one at Y(0). At Y(0) the outcomes do not change with Z,
so with one set S the combined p-value has P(p <= t) <= t. With a set S(Z)
CMRSS compares the observed statistic with a null distribution computed as
if S(Z) had been the set at every assignment. The last step then no longer
follows. I did not read the paper for this, so the argument is mine. An
example (size_case.R): 10 units, 5 treated,
all 252 assignments, y0 = (0, 0, 0, 6, 0, 0, 5, 2, 0, 1). Unit 1 falls by 6
when treated, unit 10 falls by 1, and no other unit has an effect. H_{10,0},
no effect above 0, is true. The observed b is 0 in 126 assignments, 0.6 in
56, and 0.7 in 70, so the lowest zeta is 1.01, 1.48, or 1.9. With the set
chosen as cmrss() chooses it, 38 of 252 assignments have p <= 37/252. With
the set fixed at 1.01 to 5, or at 1.48 to 5, no t has P(p <= t) > t.

The excess is one assignment in 252. It was the largest that a search of
645 random small cases found at t <= 0.25 (size_search.R), so I do not
claim it is large. It does mean that the promise in POINT.md, coverage of
at least 0.95, is not proved for the default when ties move the lowest
zeta. This is a question about the rule, for Jake, and not a defect of a
test. A test of size with tied outcomes and effects of this kind would
record whatever he decides.

### 2.2 Every test uses set = "treat" where cmrss() defaults to set = "all" (read)

The header of the test file (lines 65 to 67) says so. HANDOFF.md says the
share b for control units waits on a simulation and that the present code
is Claude's placeholder. R/cmrss.R line 117 marks it. But
R/cmrss_choosing_s.R lines 63 to 66, the text of ?cmrss, states the
placeholder as the rule: "The share b is computed from the outcome in the
formula, for the treated and the control units alike". No test fixes or
flags the behavior for set = "all" or set = "control". A user who calls
cmrss() with its defaults gets the untested, undecided branch.

### 2.3 Expected values I could not trace to the deck or to a recorded decision

Each of these is marked in the test as "the team lead's reading ... for
Jake to confirm". HANDOFF.md records that Jake approved the test file on
2026-12-14. It does not record a decision on each reading.

- Line 277: default_degrees(2) is 2 for a completely randomized experiment
  of two units.
- Lines 474 and 541: a stratum whose set is its highest zeta alone repeats
  that value K times. Line 541 is the last expectation of the test at line
  518, whose other expectations follow decision C.
- Line 300: the existing ties warning counts as the warning Jake asked for
  when every outcome is the same.
- Line 584 onward: print() ends its summary line with ", except:".
- Not in any test: default_degrees_strata() treats strata of 1 unit as
  pairs (R/cmrss_scores.R line 189, all(nb <= 2)), and a stratum of 1
  beside larger strata gets zeta = 1 repeated. I ran
  default_degrees_strata(c(1, 2, 12)) and got 1 five times for the first
  stratum.

HANDOFF.md lines 386 to 395 record two more choices as unconfirmed on
2026-12-13: the correlation 0.98 is fixed and is not an argument, and the
highest zeta is n/2 itself when n is odd. I searched the rest of HANDOFF.md
for both. The header records Jake's decision of 2026-12-14 that the tests
require a correlation of at least 0.98 after rounding. That decision takes
0.98 as given. I found no line about odd n. The deck offers 0.98 as an example of a
researcher's choice (slides 16 and 18).

### 2.4 "Warns when every outcome is the same" cannot fail (read)

Line 300. The second half expects at least one warning.
check_outcome_ties() already warns for any tied outcomes. The first
half of the same test suppresses that warning for 9 tied of 10. So the
expectation holds with or without the code for decision B. The test
comment says this.

### 2.5 The deck against HANDOFF.md and the tests (read and recomputed)

I found no disagreement on a number. What I traced (defaults.R):

- Lowest zeta 1.01: slides 4, 13, 24. Tests at lines 186, 258.
- Slide 7's formula and table: 1.22, 1.48, 1.90, 2.74, 5.25 at b = 0.5 to
  0.9. The formula gives 1.01 at b = exp(-1/1.02) = 0.3752, the deck's "38
  percent". Tests at lines 254 and 288 match. The 1.05 at b = 0.4 comes
  from the formula and is not on the slide.
- Highest zeta n/2 (slide 10) and n_s for "strata first" (slides 11, 24).
  com_block_conf_quant_larger() has comb.method = 1 as its default, which
  is "strata first".
- Ratio at most ((1 + sqrt(1 - 0.98^2))/0.98)^4 = 2.2406 (slides 16, 18)
  and the count of slide 17. default_degrees(1000) is 1.01, 1.6, 2.86,
  5.56, 11.39, 23.9, 50.8, 108.61, 232.88, 500, the ten values of slide 18,
  with ratio 2.149 (the slide says 2.15).
- Slide 19's sets for strata of 10, 50, 100: the code returns them, with
  22.55 where the notes print 22.5. The test says so.
- The arithmetic in the comments: ratios 2.24041 at 290 units and 2.24048
  at 1452, (99/1.02)^(1/5) = 2.497, 5.67, 3.97, 4.15 ratios, 8 values at
  233 units. All correct.
- Lowest correlations: I recomputed 0.98204 (n = 12), 0.98033 (290), and
  0.98014 (1452) with the test's 300 grid points. With 3000 grid points
  they are 0.98186, 0.98005, and 0.98002. All eight sizes up to 3000 at
  which the set is about to gain a value stay at or above 0.9801 on a
  200-point grid. At 1452 units the 300-point grid is 0.00012 above the
  3000-point value. The margin over 0.98 is 0.00002. So the test at
  line 202 would not fail for a lowest correlation slightly below 0.98. A
  finer grid in lowest_correlation() would close that.

Three places where the sources differ from what a test comment says:

- Lines 398 and 450 cite "Slide 19" for the rule that b is each stratum's
  own. The slide does not state it. The notes for slide 19 do
  (talk_outline_q.md line 1293). Slide 13 says "We have not tested any
  lowest degree in an experiment with strata."
- The simulations behind slide 7's table broke ties at random
  (rule/starting_points_lib.R ranks with ties.method = "random", and
  rule/memo_rule_ties_strata.md, "Terms", says so). CMRSS ranks tied units by the
  order of the rows. The rule of slide 7 applies only when more than 38
  percent of the units are tied. POINT.md says CMRSS does not claim to be
  useful for heavily tied outcomes.
- rule/memo_rule_ties_strata.md gives the threshold as 1/e = 0.37 and
  recommends 2 or 1.22 as the lowest zeta. The deck replaced both. The
  tests follow the deck.

### 2.6 The diff of test-cmrss.R (read and run)

The six changed tests take the default from default_degrees() and
default_degrees_strata(), so they check that cmrss() passes those values
on. They cannot detect a wrong default. The other file tests the default.
The change of c from 1 to 1.5 at line 143 is sound: the comment gives
p-values that differ by k and by the set of zeta. I did not recompute those
four p-values.

## Titles or comments that say more than the body checks

- test-whole-number-polynomial-cre.R lines 91 to 93: the claim about
  1599/1770 or 1598/1770 (section 1.3).
- Same file, line 240: "more treated than control units ... give the
  p-value on paper" holds for one zeta, listed draws, and no tie (1.1).
- Same file, header lines 33 to 37: "on every route through CMRSS". The
  combined test and drawn assignments are covered only with fewer than half
  treated.
- test-cmrss-default-degrees.R line 300: "warns when every outcome is the
  same" (2.4).
- Same file, lines 398 and 450: "Slide 19" (2.5).
- test-whole-number-cre-unchanged.R lines 102 and 169: both titles describe
  0.2.24. HANDOFF.md already lists the second.

## Tests I judged sound

test-whole-number-polynomial-cre.R:

- line 54, 55/1770 at zeta = 15.501 (hand derivation, reference, and my
  decimal check agree);
- line 64, the five degrees for 60 units, 59 observed assignments each;
- line 101, zeta = 29.5;
- line 120, std and scale;
- line 144, the combined count 91;
- line 159, 1200 units with 3 treated at zeta = 600 and 599.5;
- line 184, drawn assignments with 5 treated of 1000;
- line 219, k below n, for the order of the statistics;
- line 275, the confidence limit for k = n;
- line 303, the error for more than three decimals.

test-cmrss-default-degrees.R: lines 167, 176, 202, 233, 254, 288, 320,
350, 362, 372, 396, 417, 423, 433, 449, 460, 544, 569, the first two parts
of 584, and 518 apart from its last expectation (2.3). Line 489 is sound
for what it checks (2.1).

## What I did not check

- Besicovitch's paper itself.
- devtools::check().
- The stratified functions, and the four p-values in the comment at
  test-cmrss.R line 143.
- The keys with m_total > m in R/exact_keys.R, which neither the tests nor
  my runs reached.
