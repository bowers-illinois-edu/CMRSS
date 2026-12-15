# Instructions for Claude in CMRSS

Jake wants an independent evaluation of the five changes in
`memos/fastRI-proposal.md`. Start with the current CMRSS checkout.
Read `POINT.md`, `CLAUDE.md` and the current work in `HANDOFF.md`.
Leave unrelated work in place. The prototype used CMRSS 0.2.25 at
`d9299ff`. Check the differences if the checkout has moved.

## Evaluate the proposal

Read `R/CMRSS_CRE.R`, `R/whole_sums.R`, `R/null_stats_cre.R` and
the calls from `R/cmrss.R`. Evaluate each change for correctness,
speed and ease of maintenance. In particular, would you add compiled
code to CMRSS for the two operations on RIQITE whole numbers?

The first pull request should keep CMRSS's own draws
and the current public interface. Limit the work to whole-number
Stephenson scores under complete randomization. Keep the existing
behavior for supplied assignments, other scores, mixed methods
and blocks. Leave polynomial defaults and p-value conventions alone.
Do not add fastRI as a dependency or switch samplers.

## Write tests before implementation

Write readable tests in `tests/testthat/` that can run without
fastRI or the sibling checkout. Use the current R calculations
and independent enumeration where feasible. Check these cases.

- CMRSS breaks ties in adjusted outcomes by row order. Include
  every null sum equal to the observed sum in the upper tail.
  In the eight-unit example in `test-joint-observed.R`, the minimum
  p-value over scores is 3/56 in the original order and 9/56 in reverse.
- Check large sums that differ only in their lowest digits. Include
  a carry into a new digit and change the order of the scores.
- Compare both treatment labelings with unequal group sizes. Check
  both one-sided p-values, a nonzero combined p-value, all lower
  limits and the final random number state. Verify the draws across
  the 1,000-draw boundary.
- Check that we reuse the original treated order within a labeling
  but recalculate the adjusted ranks for each hypothesis. Reuse
  endpoint values only within a single search. Check that other
  methods still give their original results.

Ask an independent agent to review whether the tests would detect
wrong statistical results. Revise the tests as needed. Show Jake
your assessment and the tests. Wait for Jake's approval before
writing the implementation or running the new tests. Raise any
unresolved design choice with him.

## After Jake approves the tests

Implement the approved changes in CMRSS. Use the prototype as a
reference. Its patches modify shared functions and its private
benchmark wrappers do not belong in the package. Keep the R
calculations available for comparison. Run the tests and compare
the complete analysis against the original version. Show Jake
the results before running `devtools::check()`. Leave commits,
pushes and pull requests to Jake unless he asks for them.

## Local references

In `~/repos/fastperm/`, read `docs/cmrss-sampler.md` for the results
and `dev/cmrss-benchmark/cmrss-sampler.md` for the commands.
In `dev/cmrss-benchmark/`, see `test-cmrss-sampler.R`, the other
`test-*.R` files, the five patches, `joint-observed.cpp` and
`whole-tail.cpp`. The prototype requires fastRI only in the
benchmark environment.

Keep the longer timing comparison separate from the package tests.
Use 500 units, seeds 601, 602 and 603 and 10,000 assignments per
call. With seed 602, check that the lower limits for effects 37
and 475 are -3.92 and 0.57. Compare all 500 limits for each seed.
