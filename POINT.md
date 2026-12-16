# The point of the package

Two groups of people use CMRSS. The first group is researchers who evaluate
programs with randomized experiments and want to say more than what the
average effect was: how many units gained, whether anyone could have been
harmed, and how large the largest effects were. The second group is the
authors and readers of the paper that proposes the combined rank test. That
paper is in `~/repos/combined_stephenson_tests` and is in revision for the
Annals of Applied Statistics. The paper's applications and simulations call
CMRSS, and so does anyone who runs the paper's code again.

A unit's individual effect is its outcome if treated minus its outcome if not
treated. After installing CMRSS, a researcher should be able to test the
hypothesis that the k-th smallest of the individual effects is at most a
number c. The researcher should be able to do this in a completely randomized
experiment or in a stratified one, with `cmrss()` or with the functions that
`cmrss()` calls, and without choosing one rank statistic in advance. The
researcher should also get a lower confidence limit for the k-th smallest
effect at every k. At the 95 percent level, for example, the probability over
the random assignment that every limit is at or below its own effect is at
least 0.95. From the limits the researcher should be able to report how many
units the data show to have had a positive effect. A person who runs the
paper's code again should be able to install the version of CMRSS that the
paper's `renv.lock` records and get the paper's numbers again.

The difference CMRSS is meant to make is that a researcher can use the
combined test without programming it. A p-value or a limit that CMRSS returns
should be the one that the paper's definition of the test gives for the data
and the assignments used. A test statistic is a sum of the rank scores of the
treated units. R stores most fractions only approximately, so two sums of
scores that are equal on paper can differ in about the 16th digit. Which of
two test statistics CMRSS treats as the larger should not depend on the
rounding.

CMRSS does not claim that its p-values are the ones that every possible
assignment would give. Unless the user lists every assignment, CMRSS draws
assignments at random, and its p-value approximates the one that all
assignments would give. CMRSS does not claim to be useful for binary or
heavily tied outcomes. With such outcomes CMRSS ranks tied units by the order
of the rows in the data and warns the user.

CMRSS does not claim that its two solvers always agree. In a stratified
experiment CMRSS sends an optimization problem to a solver, HiGHS or Gurobi,
to compute the value that it compares with the test statistics of the drawn
assignments. Each solver computes with rounded numbers, and the two do not
always return the same value.

CMRSS does not claim that `main` gives the numbers of the paper as submitted.
Versions 0.2.19 and 0.2.21 changed some p-values, for the reasons that
`NEWS.md` gives. Version 0.3.0 computes the confidence limits for stratified
experiments in a new way, which lowers some of the paper's limits. One more
finished change would also change the paper's numbers, and Jake is holding it
off `main` until the paper is published. It replaces the p-value count /
draws with (count + 1) / (draws + 1), where draws is the number of
assignments drawn and count is the number of them whose test statistic is at
least as large as the observed one.
