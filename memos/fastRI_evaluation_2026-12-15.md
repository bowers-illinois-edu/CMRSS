# Evaluation of the proposal to make the CMRSS confidence limits faster

Jake asked Claude to evaluate Codex's proposal for speeding up CMRSS,
`memos/fastRI-proposal.md`. Claude recommended R code only. On 2026-12-15
Jake chose the C++ code and asked for the three R changes to apply to
polynomial scores too. Claude wrote the code. Jake approved it and the
tests, and told Claude to commit them and put them on `main`.

## The five changes

All five are in the code for completely randomized experiments. To find
each lower limit, CMRSS computes the combined test at many values of c.

1. CMRSS now computes the test three times at each end of the range of c
   that it searches. It would compute it once.
2. CMRSS now sorts the treated outcomes again at every value of c. It would
   sort them once.
3. At each value of c, CMRSS now ranks the outcomes, with c subtracted from
   those of the treated units, once for each score. It would rank them once
   for all the scores.
4. C++ code would add the scores of the treated units.
5. C++ code would find how many null statistics are at least as large as
   the observed one.

## Claude repeated the proposal's example

Claude made the five changes in a copy of CMRSS at commit d9299ff and ran
the proposal's example: 500 units, 250 of them treated, four Stephenson
scores, and 10,000 assignments per call. For each of the proposal's three
seeds, the combined p-value and all 500 lower limits were identical to
those from the current code. Jake is holding two other changes
off `main` because they change the paper's numbers. These five changed no
number in this example. Claude has not run the paper's code with them.

## R code gives most of the speed

Claude also wrote R code that does the work of changes 4 and 5. These are
median seconds on the laptop, over the three seeds, for the test and all
500 limits.

| Version | Seconds |
| --- | ---: |
| Current CMRSS | 9.73 |
| Changes 1 to 3 | 5.40 |
| Changes 1 to 3, with 4 and 5 written in R | 2.64 |
| Changes 1 to 3, with 4 and 5 written in C++ | 1.98 |

CMRSS now stores each null statistic without rounding, in RIQITE's form.
Claude's R code stores each one a second time, as an ordinary R number, so
that R's `findInterval()` can search all of them at once. Ordinary R
numbers are rounded. So the code uses the existing comparison
without rounding for any null statistic that is very close to the observed
one. Equal statistics still count as equal.

Claude compared the p-values from the R code with those from the current
code for all 924 ways to treat 6 of 12 units, because every observed
statistic there equals some null statistic. Claude also compared them in
designs of 60, 500 and 2,400 units. No p-value differed. None of the
package's existing tests failed.

With C++ code in CMRSS, a person who installs it from GitHub on a Mac or on
Windows needs a compiler, which they do not need now. On Linux, R usually
compiles packages that CMRSS already uses, such as `gmp`.

## Polynomial scores can be faster too

The proposal covers Stephenson scores only. On the branch
`whole-number-polynomial`, `cmrss()` uses polynomial scores unless the user
asks for others. Claude applied changes 1 to 3 to polynomial scores. The
time fell from 16.5 to 8.3 seconds with one seed and from 16.3 to 8.7 with
another. The p-values and limits were identical.

## What does not get faster

One combined p-value takes about 0.3 seconds with or without the changes,
because a single test needs only one value of c. A
simulation that computes only p-values gains nothing. Stratified
experiments use other code, which the proposal does not change. Claude
timed one simulated data set.

## The tests

The tests are in `tests/testthat/test-whole-cpp-cre.R` and
`tests/testthat/test-faster-limits-cre.R`. An
independent agent reviewed them and found no wrong expected value. The agent
named three mistakes that a programmer could make and that the first draft
of the tests would not have caught:

- The C++ code returns too small a sum when it adds many large scores.
- The code stops with an error when CMRSS adds one score in the list as
  ordinary numbers and the others without rounding.
- The code uses one score's sum for another score when the user combines
  Stephenson and polynomial scores.

Claude added tests for all three. The agent has not seen those.

## The code in the package

Claude wrote the five changes in the package. The C++ code is in `src/whole_numbers.cpp`. The other changes are in
`R/CMRSS_CRE.R` and `R/whole_sums.R`. None of the package's tests failed.
Four were skipped, as they were before the change. They test the p-value
(count + 1) / (draws + 1), which is not in the package yet.

Claude ran the proposal's example again with the changed package, for seeds
601, 602 and 603. The combined p-value, all 500 limits and the final state
of R's random number generator were identical to those from CMRSS 0.2.25 for
both kinds of score. These are median seconds over the three seeds.

| Scores | CMRSS 0.2.25 | Changed package |
| --- | ---: | ---: |
| Stephenson | 9.81 | 1.96 |
| Polynomial | 16.44 | 8.63 |

The combined p-value is 0 in all of these runs, so they say little about
p-values. The new tests therefore include an analysis of 64 units whose
combined p-value is 2 x 18/1001 with Stephenson scores and 2 x 21/1001 with
polynomial scores. Those p-values also equal the ones from CMRSS 0.2.25.

## The check and the commit

Claude ran `devtools::check()` on 2026-12-15 with the changes in place. It
gave 0 errors, 0 warnings and 0 notes. Jake then told Claude to commit the
work as version 0.2.26 and to put it on `main`. The scripts for the timings
are in `memos/fastRI_evaluation_2026-12-15_check/`.
