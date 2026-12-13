# How CMRSS gets RIQITE's whole-number functions before the pull request to RIQITE is merged

Claude wrote this memo for Jake on 2026-12-13. It ends with one decision,
and below the decision it records what Jake chose that day.

## Why a decision is needed

`pval_cre()` in CMRSS 0.2.23 gives an incorrect p-value in the two examples
with Stephenson scores that the memo for Luke Miratrix uses
(`~/repos/riqte-check/riqite_memo_for_luke.qmd`). I reran both in CMRSS on
2026-12-13. In each example
the outcomes are 1 to n, two units are treated, every assignment of two
treated units is listed, and the hypothesis is that no unit has a positive
effect (k = n, c = 0). The correct p-value comes from adding the scores
`choose(r - 1, s - 1)` as whole numbers with the R package gmp.

```r
devtools::load_all("~/repos/CMRSS_jake")
library(gmp)

# One example: n units with outcomes 1 to n, Stephenson scores with
# parameter s, and the two units in `treated` treated.
check <- function(n, s, treated) {
  Y <- 1:n
  Z <- as.numeric(1:n %in% treated)
  # Every assignment of two treated units, one column each.
  Z_all <- assign_CRE(n, 2, Inf)
  p <- pval_cre(Z, Y, k = n, c = 0, Z.perm = Z_all,
                method.list = list(name = "Stephenson", s = s, scale = FALSE))
  # The same test with whole-number scores, which gmp adds without rounding.
  scores <- chooseZ(0:(n - 1), s - 1)
  observed <- scores[treated[1]] + scores[treated[2]]
  pairs <- utils::combn(n, 2)
  all_statistics <- scores[pairs[1, ]] + scores[pairs[2, ]]
  c(cmrss = p * ncol(Z_all), correct = sum(all_statistics >= observed),
    assignments = ncol(Z_all))
}
check(60, 10, c(11, 60))
#>       cmrss     correct assignments
#>          75          65        1770
check(100, 30, c(31, 100))
#>       cmrss     correct assignments
#>         101          71        4950
```

So CMRSS gives 75/1770 = 0.0424 where the correct p-value is 65/1770 =
0.0367, and 101/4950 = 0.0204 where the correct p-value is 71/4950 = 0.0143.

The correction is to add the scores as whole numbers and compare the sums
with no tolerance. The functions that do this are in RIQITE only on the
branch `whole-number-rank-sums` of your fork `jwbowers/RIQITE`, at commit
`953192c`. Pull request 2 on `li-xinran/RIQITE` asks Luke and Xinran Li, who
maintain RIQITE, to merge that branch, and they have not answered it.
CMRSS's DESCRIPTION installs RIQITE from the `main` branch of
`li-xinran/RIQITE`, which does not have the functions. So before I write
code you have to choose where CMRSS gets them.

## What I checked

### CMRSS's tests give the same results with the branch installed

I installed `~/repos/RIQITE` at `953192c` into a library in my scratch
folder. I did not change this project's renv library or DESCRIPTION. Then I
ran `devtools::test()` on CMRSS 0.2.23 twice, once with each RIQITE.

    RIQITE that the tests loaded               failed  passed  skipped
    54a3448, in this project's renv library         0     796        4
    953192c, the branch, in the scratch library     0     796        4

The four skipped tests are tests of `perm_pvalue()`, the function that would
compute the p-value (count + 1) / (draws + 1). That function is not written
on `main`, because you are holding that change until the paper is published.

### The branch is one commit ahead of what a new install gets today

The `main` branch of `li-xinran/RIQITE` is at `b45b820`, which already
contains Luke's change `1a0cbd6`. The branch is `b45b820` plus the one commit
`953192c`. The `renv.lock` of this project and the `renv.lock` of
`~/repos/combined_stephenson_tests` both record RIQITE at `54a3448`, which is
older than Luke's change. So a person who installs CMRSS today without renv
already gets Luke's change in RIQITE, and installing the branch instead adds
one commit to that, the commit you wrote. The paper's recorded library has
neither.

### The branch does not build CMRSS's polynomial scores

The note of 2026-12-12 in `HANDOFF.md` says CMRSS should use the whole-number
functions for its polynomial scores too. The branch's `whole_scores()` builds
Wilcoxon and Stephenson scores only. CMRSS's polynomial score for rank r is
`(r / (n + 1))^(zeta - 1)`, where zeta is the degree, which the score list
calls `r`. Every score has the same denominator, so the
whole-number score is `r^(zeta - 1)`. The branch's `as_whole()` accepts an
ordinary number only below 2^53 = 9.0e15, because R stores larger whole
numbers only approximately. With zeta = 10 the score `r^9` reaches 2^53 at
rank 60. With zeta = 6 the score `r^5` reaches 2^53 at rank 1553. The teacher
data have 233 units, and 233^9 = 2.0e21.

The branch stores a whole number above 2^53 as its digits in base 2^32, with
each digit in its own ordinary number. The memo you sent Luke calls those
digits pieces. To build `r^9` in pieces without rounding, CMRSS would start
from r and multiply by r eight times. The branch exports functions that add,
compare, and subtract whole numbers in pieces, and none that multiplies. So
for polynomial scores CMRSS needs one more function, whichever way you choose
below. After this decision I will ask you whether polynomial scores
belong in this first round of work with `pval_cre()`. The tests and code for
Stephenson and Wilcoxon scores do not depend on the answer.

## The three ways

### Depend for now on the forked RIQITE at jwbowers/RIQITE

The `Remotes:` line of DESCRIPTION would read `jwbowers/RIQITE@953192c`, which
tells R to install RIQITE from your fork as it stood at commit `953192c`. No
arithmetic code is added to CMRSS, and the 796 tests above give the same
results. The arithmetic stays in one place, as you chose on 2026-12-12 when
you said RIQITE should hold the code and CMRSS should call it. A fixed commit
stays the same if Luke and Xinran ask for changes to the branch, so CMRSS
changes only when we change that line.

This way has three drawbacks. Until the merge, the DESCRIPTION in David
Kim's repository would point to your personal fork. The paper's project, and
the container image in which the simulations run on the Campus Cluster, would
have to install that RIQITE before they could use the corrected CMRSS. And
the function for polynomial scores would be either a small function in CMRSS
or a new commit that I would add to the branch of pull request 2. You have
said that I push nothing to that branch without your word.

### Wait for Luke and Xinran

No code is written until they merge or ask for changes. I could still write
the tests now, because the tests compare CMRSS with gmp and do not call
RIQITE. Nobody knows how long the wait is.

### Keep a copy of the functions in CMRSS

I would copy `R/whole_numbers.R` (310 lines) and `R/whole_number_methods.R`
(48 lines) into CMRSS as internal functions, with their tests. CMRSS would
then not depend on the pull request, and the function for polynomial scores
would go into the copy. The drawback is that the arithmetic exists twice. If a
reviewer finds a fault in RIQITE's copy, someone has to correct CMRSS's copy
by hand. On 2026-12-12 you said home-made arithmetic is hard to check, and a
copy doubles what has to be checked.

## What I recommend

Depend for now on the forked RIQITE, at the fixed commit `953192c`. It adds
the least code, the
existing tests give the same results, and it keeps the arithmetic in one
place. Whichever way you choose, I would put every call to a whole-number
function in one internal file of CMRSS. The pull request tells Luke and
Xinran that they may replace the branch's own arithmetic with the gmp
package. If they do, the functions' code and perhaps their names will change,
and then only that one file of CMRSS has to change.

I would do the work on a new local branch of CMRSS and push nothing. The
tests need gmp for the correct p-values. I would add gmp to `Suggests:` in
DESCRIPTION and write each such test to skip itself on a machine where gmp is
not installed.

## The decision

How should CMRSS get the whole-number functions before the pull request to
RIQITE is merged: by depending for now on the forked RIQITE at
`jwbowers/RIQITE`, by waiting, or from a copy inside CMRSS?

## What Jake decided on 2026-12-13

Jake wants the corrections in CMRSS right away, so CMRSS does not wait for
the merge. CMRSS depends for now on the forked RIQITE at `jwbowers/RIQITE`.
No RIQITE code is copied into CMRSS, because Jake does not want the code to
exist twice.

Jake also decided that this round of work covers polynomial scores. The
function that builds `r^(zeta - 1)` without rounding goes into RIQITE, on a
new branch of the fork that starts from the branch of pull request 2, so that
the pull request does not change. Claude asks Jake again before pushing
anything to the fork. A degree that is not a whole number, such as 2.5, has
no whole-number score and keeps the 1e-9 tolerance.
