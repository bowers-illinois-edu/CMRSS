---
next: No action or decision waits on Jake in CMRSS. On bwmini, CMRSS's tests and the paper's tests ran with Gurobi and HiGHS installed. Of the paper's scripts Claude ran only the stratified teacher analysis with HiGHS and its first call with Gurobi.
kind: code
project_kind: R package
milestone: CMRSS version released with the AOAS resubmission of the combined Stephenson paper
sessions_to_milestone: 3
waiting_for:
---

# HANDOFF: CMRSS paper-vs-code audit

## Work moved to bwmini (2026-12-20)

Jake is traveling. CMRSS work continues on bwmini in `~/repos/CMRSS`, which
is the same repository as `~/repos/CMRSS_jake` on the laptop. Claude set
bwmini up on 2026-12-20 and changed no CMRSS code.

- `main` was at db2149b on both machines. On bwmini `devtools::test()` gave
  0 failures, 2547 passes, and 9 skipped tests.
- Later on 2026-12-20 someone made three commits on bwmini under Jake's
  name. `main` is now at fbaa181 (CMRSS 0.3.1.9002) and requires fastRI
  0.2.0. The three commits are on Jake's fork, where GitHub's checks
  succeeded. On 2026-12-21 Jake asked Claude to push `main` to David's
  repository. David's repository now has the three commits too. With Jake's
  consent Claude then installed fastRI 0.2.0 in CMRSS's renv library on
  bwmini. `devtools::test()` at CMRSS 0.3.1.9002 gave 0 failures, 2547
  passes and 9 skipped tests. Five of the 9 need Gurobi. The other four
  test the Phipson and Smyth correction of the p-value. Jake holds that
  correction off `main` until the paper is published.
- The CMRSS folder uses renv. Claude installed the packages that `renv.lock`
  records, and then fastRI 0.1.1, highs, devtools, testthat, randomizr, and
  RItools, which `renv.lock` does not record. `renv.lock` is unchanged.
- On 2026-12-21 Jake asked Claude to install Gurobi on bwmini. Claude
  downloaded Gurobi's signed installer for 13.0.3, the version in the paper's
  `renv.lock`. The installer writes to `/Library` and needs an administrator's
  password, which Claude does not have. So Claude unpacked it to
  `~/gurobi1303` and installed Gurobi's R package, gurobi 13.0-3, in CMRSS's
  renv library. The package's compiled file, `libs/gurobi.so`,
  stores the path of Gurobi's library as `/Library/gurobi1303/...`, where
  nothing is installed. With `install_name_tool` Claude changed that path
  to `~/gurobi1303/macos_universal2/lib/libgurobi130.dylib`. Claude then
  signed the file again with `codesign -f -s -`, which macOS requires after
  such a change.
  Anyone who reinstalls the R package must repeat both commands. R now loads
  gurobi. The installer is in `~/Downloads`.
- Gurobi's licence server gives an academic licence only to a request from
  a university network. bwmini is not on one. So Jake ran
  `grbgetkey --input` on koelsch with the description of bwmini that
  `grbprobe` printed. The licence is at `~/gurobi.lic` on bwmini. In that
  file the host is bwmini.local and the expiration date is 2027-12-21. With
  the licence Gurobi solved Claude's small test problem. `devtools::test()` at CMRSS 0.3.1.9002 then
  gave 0 failures, 2561 passes and 4 skipped tests. The five tests that
  need Gurobi ran and none failed. Three of them compare HiGHS with Gurobi
  and accept a relative difference of 2 percent, or 5 percent in one
  comparison. R skipped only the 4 tests of the Phipson and
  Smyth correction.
- On 2026-12-22 and 2026-12-23 someone added four commits to `main` in
  Jake's fork under Jake's name. The last is be09fcf. At be09fcf CMRSS is
  version 0.3.1.9004 and requires fastRI 0.2.2. In d7cefbd, one of the
  four, the author changed the code so that CMRSS keeps each unit's block
  label in the rank tests and in the drawn assignments. On 2026-12-24
  Claude fast-forwarded `main` on bwmini to be09fcf and installed fastRI
  0.2.2 in CMRSS's renv library on bwmini. `devtools::test()` then gave 0
  failures, 2596 passes and 4 skipped tests, with Gurobi and HiGHS
  installed. David's repository is still at 598a8fb. Nobody has pushed
  the four commits to David's repository.
- On 2026-12-21 Jake asked Claude to set up the paper's renv library on
  bwmini. Most of it was already installed. In `combined_stephenson_tests`
  Claude ran `renv::restore()`. renv then installed CMRSS 0.3.1 (fc70e55),
  RIQITE 1.0.2 and gmp. renv had already installed gurobi 13.0-3 from `renv/cellar/`, in
  renv's cache. Claude changed the path in that copy of `libs/gurobi.so`
  with the same two commands as for CMRSS's library. Claude then repeated
  the first Gurobi call of `code/sre_elec_teacher_run.R` with the paper's
  seed. The 164 limits from that call equal row 1 of `all.result.sre.trt` in
  `data/sre_elec_teacher_results.rds`. `make test` gave
  405 passes and 1 failure. The failing test, at line 83 of
  `tests/testthat/test-bonferroni-bounds.R`, expects the percentages of
  teachers who benefited to be 28, 27, 23, 34 and 31. Those are the
  percentages of the submitted paper. The stored results and `main.tex`
  have had 27, 24, 20, 31 and 29 since commit 186b1f7. So nobody
  updated the test's expected values when the paper's numbers changed. The
  test uses no solver and no random draws, so it should fail on any machine. With
  Jake's consent Claude changed the expected values to 27, 24, 20, 31 and
  29 in commit 3ed21bf of `combined_stephenson_tests`. `make test` then gave 406
  passes and 0 failures. `renv::status()`
  also says that scripts in the paper's repository use devtools and fastRI,
  which `renv.lock` does not record.
- bwmini's highs is 1.15.1.2 and the laptop's is 1.12.0-3.
  On 2026-12-21 Claude ran the paper's stratified teacher analysis on bwmini
  with CMRSS 0.3.1 under each version of highs. All 4,660 lower
  confidence limits were equal under the two versions. They also equal the
  Gurobi limits that the paper reports. Claude did
  not compare the values that the two versions of highs return for each
  optimization problem. The memo is in `combined_stephenson_tests` at
  `Memos/cmrss_speed_2026-12/highs_versions_2026-12-21/README.md`. Claude
  committed it as 56ed7ad and pushed it.
- Over ssh, git on bwmini cannot use the ssh key for GitHub. Claude pulled
  with the `gh` login:
  `git -c credential.helper= -c credential.helper='!gh auth git-credential' -c url.https://github.com/.insteadOf=git@github.com: pull --ff-only`.
  A plain `git push` will fail. Ask Jake before changing git settings.
- Codex does the fastRI work on bwmini in `~/repos/fastRI-joint`. Leave
  `~/repos/fastRI` and `~/repos/fastRI-joint` to Codex. If CMRSS should use
  a changed fastRI, install it into CMRSS's renv library, with Jake's consent.
- To push from bwmini, put the same three `-c` options before `push`.

## The deck sent to Xinran, computed again with CMRSS 0.3.1.9001 (2026-12-18 and 19)

Jake asked Claude to compute the numbers of the deck `slides_q.pdf` again
with CMRSS 0.3.1.9001 (6f6e050), fastRI 0.1.0 and RIQITE 1.0.2, and to
compare results and run times with the CMRSS 0.3.1 rerun of the same day.
The memo is `Memos/cmrss_speed_2026-12/deck_rerun_fastri_2026-12-18/README.md`
in `combined_stephenson_tests`, committed as 75f5071 and pushed. Nothing in
CMRSS's R code changed in this session.

### What the rerun found

- Claude built a second copy of CMRSS from the source at 6f6e050 and
  changed one line. In that copy, `cre_draws()` in `R/cre_draws.R` asks
  fastRI for `sampler = "R"` instead of `"cpp_rule"`. That sampler calls `sample.int(n, m)` once per assignment,
  as CMRSS 0.3.1 did. In 30 checks (10 to 70,000 units, two seeds) this
  copy drew the same assignments as 0.3.1 and left the random number
  generator in the same state. With this copy every p-value and table of
  the deck equals the 0.3.1 rerun: 46,800 p-values of
  `slide21_reproduce.R`, 96 starting-point settings, and the p-values and
  tables of slides 2, 3, 7, 10 and 21. So fastRI changed none of the deck's
  p-values computed from the same assignments.
- Jake's build uses `"cpp_rule"`. The deck's simulations treat half of
  the units, so with Jake's build they draw other assignments than 0.3.1
  drew at the same seed. In Claude's tests fastRI's
  `"cpp_rule"` drew the same assignments as `sample.int` when m was well
  below n/2 (n = 1000 with m = 1 or 300; n = 200 with m = 60). It drew
  different ones for n = 1000 with m = 499, 500, 501 and 999, and for
  n = 11 at every m tested. In the 69 of 96 settings where the effect-size search found the
  same size, a single degree's power changed by at most 0.0051 (1.2
  standard errors). Slide 21's combined test has power 0.374 to 0.698
  against 0.373 to 0.699.
- R stops at four checks in the paper's code when it runs them with
  Jake's build, because they compare with numbers stored from 0.3.1's
  assignments:
  `deck/slide21_reproduce.R`, test T6 of `rule/tests_starting_points.R`,
  `deck/tests_slide3_power.R` and `deck/tests_tied_start.R`. All pass with
  the replay copy. When the paper's
  `renv.lock` moves past CMRSS 0.3.1, someone will have to store new
  numbers for these four checks.
- Without supplied assignments, 0.3.1.9001 adds each assignment's treated
  scores in the order of the units (`cre_draw_sums()`), where 0.3.1 added
  them in the order drawn. With the same draws the null statistics of
  `null_dist_multiple()` differ from 0.3.1's by up to 5e-14. In 90 p-values
  of `comb_p_val_cre()` without `Z.perm`, the replay copy and 0.3.1 agreed
  exactly (`no_zperm_check.R` in the memo folder). Nobody has checked the
  other functions that draw their own assignments.
- On keeling, the 13 settings rerun on the same four nodes took a
  median 0.90 of their 0.3.1 time. On the laptop the timings are noisier,
  and the campus cluster's shared nodes make its times useless for this.

### Decisions

- On 2026-12-18 Jake decided that the paper uses CMRSS 0.3.1 (fc70e55).
  This session left `renv.lock`, the paper's tables and its stored p-values
  unchanged.
- On 2026-12-19 Jake asked Claude to commit the memo folder, to point this
  file's `next:` line at the memo, and then to commit and push both.

### Files and folders this session left

- Commit 75f5071 in `combined_stephenson_tests` adds the memo folder. It
  holds `README.md`, the job scripts for keeling and the campus cluster
  (`starting_points_*.sbatch`), `laptop_run.sh` and
  `check_versions_cluster.R`. It also holds the scripts that compare the
  runs (`compare_*.R`, `cluster_timing.R`, `no_zperm_check.R`) and, in
  `records/`, the campus cluster's record of each job's node and time. Copies
  of the 0.3.1 logs are in `baseline_cmrss_0.3.1_logs/` on the laptop only,
  because the repository's `.gitignore` excludes `*.log`.
- The runs wrote p-values to three new folders in the paper's
  `data/simulations/zeta_regret/`, which Git ignores. The campus cluster
  wrote `starting_points_cmrss_0.3.1.9001` with `"cpp_rule"` and
  `starting_points_cmrss_0.3.1.9001_replay` with `"R"`. Keeling wrote 13
  settings with `"cpp_rule"` to `starting_points_cmrss_0.3.1.9001_keeling`. No earlier data folder was written to.
- Keeling and the campus cluster each have a folder
  `cst_cmrss_0.3.1.9001/` for these runs, in
  `/data/keeling/a/jwbowers/repos/` and
  `/projects/illinois/las/pol/jwbowers/repos/`. Each holds the R packages
  that Claude installed for the runs and the log of each job. macOS deletes folders under `/private/tmp/` when
  the laptop restarts. So the next restart will delete Claude's working
  folder under `/private/tmp/claude-503/` and Jake's library at
  `/private/tmp/cmrss-complete.vK2uYe22/published/lib`.

### Open

- Jake has not said whether to keep or delete the three new p-value
  folders and the two remote run folders.
- Jake has not decided whether NEWS should add a sentence. It would say
  that at the same seed `"cpp_rule"` draws the assignments 0.3.1 drew when
  well under half of the units are treated.
- In `combined_stephenson_tests`, Jake added a line to `.gitignore` on
  2026-12-14 that keeps `besicovitch1940_linear_independence.pdf` off
  GitHub. Claude did not commit that line.

## Complete randomization in CMRSS 0.3.1.9001 (2026-12-18)

CMRSS now uses fastRI 0.1.0 to draw assignments under complete
randomization. The deck scripts use no stratified functions, but
we can now get different results at the same seed under complete
randomization too. The paper's stratified simulations and the
teachers' application also use the change in 0.3.1.9000.

To repeat the earlier calculations, use the paper's recorded
CMRSS 0.3.1 at fc70e55. For the version just before
this change, use 8d2b82a. At that
commit Claude had already split the default degree tests into four
files and a helper without changing the tests.

## Blocked draws in CMRSS 0.3.1.9000 (2026-12-18)

CMRSS now uses fastRI 0.1.0 for blocked assignments. A fixed seed
can give different p-values and limits after this change. The paper's
lockfile still records CMRSS 0.3.1 at fc70e55. Use that version
to reproduce analyses run with its sampler. At that point we still used the CMRSS sampler
for complete randomization.

## `min-stat-breakpoints` is on `main` as CMRSS 0.3.0 (2026-12-15)

On 2026-09-09 Jake decided to keep this branch off `main` until the paper is
published. On 2026-12-15 he decided to merge it, and Claude did. Later
sections of this file that say the branch stays off `main` are out of date.
The Phipson and Smyth correction (PLAN item 4A) stays off `main` until the
paper is published.

For a stratified experiment CMRSS now finds each confidence limit among the
differences between treated and control outcomes. Through 0.2.27 it rounded
each limit to a multiple of `tol`. Completely randomized experiments still use
`uniroot()`. `devtools::check()` gave 0 errors, 0 warnings and 0 notes.

### The paper moves to CMRSS 0.3.0 (2026-12-16)

On 2026-12-16 Jake decided that the paper uses CMRSS 0.3.0 in place of 0.2.26. He
approved the changes to the paper on 2026-12-17. Claude committed and pushed them to
the paper's repository, `combined_stephenson_tests`, as 186b1f7, 705b256 and bd2d1c7.

Commit 186b1f7 has the new `renv.lock`, the new results for the stratified teacher
experiment, the new stratified simulations and their figures. The paper now reports
that at least 29 percent of the teachers benefited with one combined method and at
least 31 percent with the other. The submitted paper reported 31 and 34 percent. Nobody has
checked whether the order of the rows changes the percentages for the completely
randomized design.

In commit 705b256 Claude corrected `code/sre_simulation_run.R`. When Gurobi failed
during a replicate, R ran the replicate again with new random data. Now R sets the
replicate's seed again first, so the second try uses the same data.

Commit bd2d1c7 adds `Memos/cmrss_speed_2026-12/sre_simulations_2026-12-16/`. Its README
says which machine ran which replicates and how the new limits compare with the old.

## The memos moved to the private repository of the paper (2026-12-15)

Jake asked Claude to take `memos/` out of the public CMRSS repositories. The
147 files that were on `main` are in `combined_stephenson_tests`, in
`Memos/cmrss_memos/`. They are still in the Git history of CMRSS. Claude deleted
the branch `whole-number-polynomial` from both repositories on 2026-12-15, after
every commit on it was in `main` and GitHub's checks of `main` succeeded.

Paths that start with `memos/` in the rest of this file are the old ones. Look
for those files in `Memos/cmrss_memos/`. The files that the next section names
are in `Memos/cmrss_speed_2026-12/` instead.

Jake also has `memos/` on his laptop, where Git ignores it. If he checks out
an older commit or a branch that has these files and then returns to `main`,
Git deletes them from the laptop. The copies in the paper's repository stay.

## CMRSS 0.2.27: stratified limits (2026-12-15)

For each confidence limit in a stratified experiment, CMRSS solved two
optimization problems and then solved the same two again. Codex proposed
solving each once. The function is `com_block_conf_quant_larger()`. Two agents
evaluated the proposal. Jake approved the change, and Claude committed it with
Codex's tests as CMRSS 0.2.27.
`devtools::check()` gave 0 errors, 0 warnings and 0 notes. The paper's
stratified analysis gives the same limits with 0.2.10, 0.2.26 and the change.
Its `renv.lock` still names 0.2.26.

- The evaluation is in `memos/sre_endpoints_evaluation_2026-12-15/README.md`.
- The limits and times from 0.2.26 are in `memos/sre_baseline_2026-12-15/`.
  Codex can compare a faster sampler with them.
- `memos/fastRI-blocked-sampler/README.md` is Codex's proposal to draw the
  stratified assignments with fastRI. Nobody has evaluated it for CMRSS.
- Jake keeps these memos out of the public CMRSS repositories. Copies are in
  the private repository `combined_stephenson_tests`, in
  `Memos/cmrss_speed_2026-12/`.

## CMRSS 0.2.26 computes limits faster and is on main (2026-12-15)

Codex proposed five changes that make the confidence limits in completely
randomized experiments faster. Jake approved the tests and the code, and
Claude committed them as CMRSS 0.2.26. Claude describes the changes, the
timings and the comparison with 0.2.25 in
`memos/fastRI_evaluation_2026-12-15.md`. CMRSS now has C++ code, in `src/`.
On 2026-12-15 `devtools::check()` gave 0 errors, 0 warnings and 0 notes.
Claude ran it before adding the NEWS entry and the version number, and ran
the tests again afterward. None failed.

Jake then asked Claude to put the work on `main`. Claude pushed every commit
of the branch `whole-number-polynomial` to `main` in both repositories,
because the faster code is built on 0.2.25. So `main` also has the
comparison of polynomial-score statistics without rounding error, the new
default values of zeta, and the argument `tied_share` with its warning. Jake
then said that the paper should use this version. Claude changed `renv.lock`
in `~/repos/combined_stephenson_tests` from CMRSS 0.2.23 to 0.2.26 (9b271aa),
with RIQITE 1.0.2 and gmp, and pushed that change (2dd4f68). Claude ran
the paper's `code/cre_elec_teacher_run.R` with both versions. Every limit
from the combined test is the same. Some limits from the Caughey et al. and
Chen and Li methods differ, by at most 0.001. Claude also ran
the simulation for the paper's Figure 1 on koelsch with 0.2.26. All 25,000
limits from the combined test equal those in the paper's `data/` folder. The
limits from the single Stephenson statistics differ by less than 1e-13. A simulation that installs CMRSS from David's
`main` gets 0.2.26.

The next section is out of date about where the repositories stand, about `devtools::check()`, about the missing NEWS entry, and about
open question 5. The other open questions there are still open.

## The default values of zeta and the warning about ties (2026-12-14)

This section records the work of 2026-12-14 on the branch
`whole-number-polynomial`. That night, at Jake's request, Claude committed
all of it. Claude pushed the branch to Jake's fork and then, at Jake's
request, to David's repository. No file was left uncommitted.

### Where the repositories stand at the end of 2026-12-14

- `whole-number-polynomial` is on Jake's fork (`origin`, which the local
  branch tracks) and on David's repository (`upstream`), at the same
  commit. `git push both whole-number-polynomial` updates both. Its
  commits above `main`, oldest first:
  - a094203 and 575f9db: CMRSS 0.2.25, which compares polynomial-score
    statistics without rounding error. Its NEWS entry is written.
  - be1a9ab: the memos of 2026-12-13 and 2026-12-14, with the scripts
    that compute their numbers and the scripts' outputs (131 files in
    `memos/`). The message of a094203 says that two of these memos are
    not committed. They are in be1a9ab.
  - aea06e3: the default values of zeta, the argument `tied_share`, and
    the warning, with their tests and help pages. DESCRIPTION still says
    0.2.25. No NEWS entry describes this work.
  - Every commit after aea06e3 changes HANDOFF.md only.
- `main` is at 5a42ef2 in both repositories. That commit is CMRSS 0.2.24
  with a repair of the check and site workflows. Nothing on `whole-number-polynomial` is in
  `main`. Whether and when the branch goes to `main` is Jake's decision.
  Nobody has asked him yet.
- The local branch `whole-number-cre` (17afcc1) is already contained in
  `main`. It is on neither remote. Claude has not deleted it.
- `min-stat-breakpoints` was at 7b983ab that day. It stays off `main`
  until the paper is published.
- Both repositories are public, so the memos in be1a9ab are public.

### Test and check status at the end of 2026-12-14

Before committing aea06e3, Claude ran `devtools::test()`. R evaluated 1578
expectations. None failed. Four tests were skipped: the tests of
`perm_pvalue()` in `test-perm-pvalue-correction.R`, which wait on PLAN.md
item 4A, as before. R gave two warnings in the tests that use
`electric_teachers`. Both are CMRSS's intended warning that 29 of 233
units share the outcome 10. Nobody has run `devtools::check()` on aea06e3.
Claude last ran a package check on the rounding work (a094203 and
575f9db), in a clean copy of the repository without the tests of the
default values of zeta. It gave 0 errors, 0 warnings, and 1 note. The note
was about the .git file of the clean copy.

### What Jake decided and what Claude wrote

Jake decided on 2026-12-14 that, when the user gives no `s`, `cmrss()` uses
polynomial scores with the values of zeta that we get from the
recommendations in his deck of 2026-12-11: from 1.01 to n / 2, with the
ratio of successive 2 zeta - 1 at most 2.24. That code is in
`R/cmrss_scores.R`, `R/cmrss.R`, `R/cmrss_print.R`, and
`R/cmrss_choosing_s.R`.

Slide 7 of the deck recommends a higher lowest zeta when a share b above
38 percent of the units have the lowest outcome. A reviewer agent found
that a b computed from the observed outcomes does not keep
P(p <= alpha) <= alpha under H_{k,c}. When some unit has an effect, the
observed outcomes change with Z, so the set of values of zeta changes with
Z. The paper's proof uses one set at every Z. Two memos give the examples
and what we could prove: `memos/zeta_from_observed_outcomes_2026-12-14.pdf`
(n = 10, P(p <= 37/252) = 38/252) and
`memos/zeta_proof_search_2026-12-14.pdf` (n = 12,
P(p <= 90/924) = 95/924). We proved P(p <= t) <= t only when the set is
the same at every Z, for example when treatment moves no unit onto or off
the lowest outcome. The reviewer's whole report is
`memos/test_review_2026-12-14.md`.

Jake then decided two things. `cmrss()` starts at zeta = 1.01 unless the
user gives b or `s`. `cmrss()` warns the user "so that they can change
their lowest zeta in the presence of such ties". Claude wrote both:

- `cmrss()` has a new argument `tied_share = NULL`: one number from 0 to 1,
  or one for each block. `R/cmrss_tied_share.R` holds
  `tied_share_for_blocks()`, which checks the argument, and
  `warn_tied_share()`.
- When the user gives neither `tied_share` nor `s`, the scores are
  polynomial, and the observed share would raise the lowest zeta,
  `cmrss()` gives one warning of class `cmrss_tied_share_warning`. With 18
  of 30 units at the lowest outcome the warning reads: "60 percent of the
  units have the lowest outcome. cmrss() used values of zeta that start at
  1.01. For such a share we recommend a lowest zeta of 1.48, which had more
  power in our simulations. To use it, call cmrss() with tied_share = 0.6.
  This 0.6 comes from the observed outcomes. With such a tied_share, we have
  proved P(p <= alpha) <= alpha only if treatment moves no unit onto or off
  the lowest outcome. Otherwise P(p <= alpha) can be above alpha. See the
  section 'Choosing s' of ?cmrss."
- `cmrss()` gives no warning with matched pairs, where the set is zeta = 2
  whatever b is. It also gives none when the lowest zeta for the observed
  share still rounds to 1.01.
- `print()` now gives "tied_share is 0.6" as the reason for a set that
  starts above 1.01, because the share is the user's argument.
- The section "Choosing s" of `?cmrss` explains why `cmrss()` does not
  take b from the outcomes.

The tests are in `tests/testthat/test-cmrss-default-degrees.R` (1,010
lines). Its header lists decisions A to G. Jake has not reviewed that
file. On 2026-12-14 R ran every test in `tests/testthat` without a
failure. Four tests in `test-perm-pvalue-correction.R` were skipped, as
before. Claude has not run `devtools::check()` and waits for Jake's word
to run it.

Open questions for Jake, one at a time:

1. Does he accept the wording of the warning? Answered on 2026-12-17: yes,
   with one change. The warning now says that the `tied_share` it suggests
   comes from the observed outcomes. The quotation above has the new wording.
   `devtools::check()` gave 0 errors, 0 warnings and 0 notes.
2. With `set = "control"`, and in the control half of the default
   `set = "all"`, CMRSS ranks -y. `tied_share` and the warning still refer
   to the lowest value of the outcome as the user gave it.
   `~/repos/combined_stephenson_tests/Memos/xinran_degrees_2026-12/deck/BRIEF_control_ties.md`
   describes a simulation that would say which share to use there. Claude
   ran it on 2026-12-17 with CMRSS 0.3.0. The report is `report.md` in
   `deck/control_ties/` beside that brief. Jake chose A on 2026-12-17: for control units b is
   the share at the lowest value of -y. CMRSS 0.3.0 does B. Claude changed cmrss() to do A on 2026-12-17, in CMRSS 0.3.1.
3. Slide 7 itself recommends a b from the observed outcomes. Does Jake
   want to tell Xinran about the two examples?
4. Should the test file be split? It is over the limit of about 300 lines.
5. Does the branch `whole-number-polynomial` go to `main`, and when?
   Version 0.2.25 changes some p-values. The simulations install CMRSS
   from David's `main`, so a merge would change what they compute.

Work that Claude still owes:

- Tests for the gaps that the reviewer found in the tests of rounding
  error (`memos/test_review_2026-12-14.md`): more than half of the units
  treated, two statistics that differ on paper by less than R's sums show,
  the tie that R breaks at zeta = 2.5 with n = 150, and the store that
  keeps only the top ranks. CMRSS returned the correct p-value in every
  case that the reviewer ran.
- A NEWS entry and a version number for the default values of zeta.
- The test at line 169 of `tests/testthat/test-whole-number-cre-unchanged.R`
  is titled "scores with no whole-number form keep ordinary numbers and the
  tolerance". Its comment says that CMRSS adds degree-2.5 scores as
  ordinary numbers with the 1e-9 rule. Since 0.2.25 (a094203) CMRSS
  compares statistics at such degrees without rounding error. The test
  passes, but its title and comment no longer state the decision.
- `devtools::check()`, when Jake says Claude may run it.
- Later: the tolerance for a `stat.null` that the user supplies, the
  stratified code, and the paper's `renv.lock`.

### The next: line as it stood during 2026-12-13 and 2026-12-14

On 2026-12-13 and 2026-12-14, each session that rewrote the header's next:
line kept the old text after the words "Earlier text of this line". Those
versions are kept here verbatim, newest first. Several of them record
decisions that no other section records: cases 2 to 6 of the default values
of zeta, rounding zeta to two decimals, reading supplied scores as their
15-significant-digit decimals, and the test of 60 digits at n = 100,000.

The version at the end of 2026-12-14: Jake reads the warning that cmrss()
now gives and says whether Claude may run devtools::check(). On 2026-12-14
Jake said that cmrss() must warn the user so that the user can change the
lowest zeta when many units share the lowest outcome. He then said yes to
the code. cmrss() now has the argument tied_share = NULL
(R/cmrss_tied_share.R). It starts at zeta = 1.01 unless the user gives
tied_share or s. When the observed share at the lowest outcome would raise
the lowest zeta, cmrss() gives a warning of class cmrss_tied_share_warning
with the share, the lowest zeta of slide 7, and the tied_share to copy. The
warning also says that we have proved P(p <= alpha) <= alpha only if
treatment moves no unit onto or off the lowest outcome
(memos/zeta_proof_search_2026-12-14.pdf). Every test in tests/testthat
passed on 2026-12-14 except four that were already skipped. At Jake's
request on 2026-12-14 Claude committed this work on the branch
whole-number-polynomial: the code as aea06e3 and the memos as be1a9ab.
Claude pushed the branch to Jake's fork (origin) and, at Jake's request, to
David's repository (upstream). The branch main is unchanged in both
repositories. Claude has not run devtools::check(). One decision waits on
Jake: with set = 'control' and in the control half of set = 'all',
tied_share and the warning refer to the lowest value of the outcome as
given. CMRSS ranks -y there, and BRIEF_control_ties.md in the paper
repository asks which share to use. Claude still owes tests for the gaps in
memos/test_review_2026-12-14.md, a NEWS entry and a version number for the
default values of zeta, and whether to split
tests/testthat/test-cmrss-default-degrees.R (1010 lines).

An earlier version: Jake reviews the rewritten tests in
tests/testthat/test-cmrss-default-degrees.R before Claude changes the code.
On 2026-12-14 Jake decided that cmrss() starts at zeta = 1.01 unless the
user supplies b or the values of zeta, and no longer computes b from the
observed outcomes (memos/zeta_proof_search_2026-12-14.pdf). Claude proposed
a new argument tied_share = NULL for cmrss(), with a message when the
observed share at the lowest outcome is above 0.38. With this decision we
no longer need the simulation in BRIEF_control_ties.md. Still owed after
that: tests for the gaps in memos/test_review_2026-12-14.md (more than half
treated, near-ties, the store of top ranks), then devtools::check().

An earlier version: Jake chooses 1 or 2 at the end of
memos/zeta_proof_search_2026-12-14.pdf (one page). The proof search of
2026-12-14 found no proof that a lowest zeta computed from the observed
outcomes keeps P(p <= alpha) <= alpha under H_{k,c}, except when treatment
moves no unit onto or off the lowest outcome. Choice 1 (Claude recommends):
cmrss() starts at 1.01 unless the user supplies b or the lowest zeta.
Choice 2: keep b from the observed outcomes and state the assumption.

An earlier version: Jake reads the result of the proof search he chose on
2026-12-14 ("Look for a proof first" in
memos/zeta_from_observed_outcomes_2026-12-14.pdf). Claude looks for a
proof, or a corrected null distribution, under which a lowest zeta computed
from the observed outcomes keeps P(p <= alpha) <= alpha under H_{k,c}, and
reports to Jake in a short memo in memos/. Until then the code for the
default values of zeta stays uncommitted.

An earlier version: Jake chooses 1, 2, or 3 in
memos/zeta_from_observed_outcomes_2026-12-14.pdf (one page): whether
cmrss() computes the lowest zeta from the observed outcomes. An independent
review on 2026-12-14 (memos/test_review_2026-12-14.md) found that with b
computed from the observed Y the values of zeta depend on Z under H_{k,c},
and in one example with n = 10 P(p <= 37/252) = 38/252. Claude recommends
choice 1: always start at 1.01 unless the user supplies b or the lowest
zeta. After his choice Claude fills the gaps the review found in the
rounding tests (more than half treated, near-ties, the store of top ranks),
then runs devtools::check().

An earlier version: After Jake clears the context, a fresh reviewer who did
not write them reads the tests for whether they state the right statistical
requirements: tests/testthat/test-whole-number-polynomial-cre.R (13 tests,
committed on the branch whole-number-polynomial) and
tests/testthat/test-cmrss-default-degrees.R with the changes in
test-cmrss.R (uncommitted). Jake asked for this second review on
2026-12-14. The reviewer reports to Jake before Claude runs
devtools::check() on the uncommitted code for the default values of zeta
(R/cmrss_scores.R, R/cmrss.R, R/cmrss_print.R, R/cmrss_choosing_s.R,
vignettes/harm.Rmd), which passes devtools::test() with 210 tests, 0
failing, 4 skipped. Jake decides where the simulation for the first of the
six cases runs. On 2026-12-14 he chose to simulate before deciding which
share b of units at the lowest value sets the lowest zeta when cmrss()
analyzes control units on -y (set = "control" and the control half of set =
"all"): the share at the bottom of -y, or the share at the lowest y. Slide
7's simulation is
~/repos/combined_stephenson_tests/Memos/xinran_degrees_2026-12/deck/tied_start.R,
with stored experiments in data/simulations/zeta_regret/. Its added set
alone took 0.56 hours on 10 cores. The control version needs new
experiments for every set. Jake chose a session in the paper repo for it,
and Claude wrote its brief:
~/repos/combined_stephenson_tests/Memos/xinran_degrees_2026-12/deck/BRIEF_control_ties.md.
Cases 2 and 3, decided by Jake on 2026-12-14: when slide 7's lowest zeta,
(1 + 1/ln(1/b))/2, would reach or pass the highest zeta, including b = 1
when every unit has the same outcome, the set shrinks to the highest zeta
alone. When every outcome is the same, cmrss() also warns. Cases 4 to 6,
decided by Jake on 2026-12-14. Case 4: b counts the units at the lowest
outcome only when at least two units share it, and is 0 otherwise, so a
pair with different outcomes starts at 1.01. Case 5: when every stratum has
2 units, cmrss() uses the single value zeta = 2 and prints that with
matched pairs every value of zeta gives the sign test. When pairs mix with
larger strata, it keeps the full set. Case 6: print() keeps one line, with
'values of zeta' in place of 'degrees', when every block's set runs from
1.01 to its own highest zeta. It adds one line for each block that differs,
with the reason. Jake also decided on 2026-12-14 that the limit of 2.24
applies before rounding and that the tests require a correlation of at
least 0.98 after rounding. Claude gave the agent its readings of four
smaller questions, written into the tests as readings for Jake's review.
The agent changed tests/testthat/test-cmrss-default-degrees.R (24 tests, 22
failing, every failure for code not yet written) and comments in
test-cmrss.R. Jake approved those tests on 2026-12-14. The agent wrote
default_degrees(), the new default in cmrss(), and the new print() in
R/cmrss_scores.R, R/cmrss.R, R/cmrss_print.R, and the new
R/cmrss_choosing_s.R, and changed vignettes/harm.Rmd. devtools::test()
gives 210 tests, 0 failing, 4 skipped. Jake decides next whether to review
that code or have Claude run devtools::check(). Until the simulation
decides the share b for control units, the code takes b for control units
from the same outcome as for treated units, at a line marked 'waits on
BRIEF_control_ties.md (2026-12-14)'. Claude chose that placeholder, and
Jake has not. The share b for control units waits on the simulation. The
rounding work is committed on the local branch whole-number-polynomial as
a094203 and 575f9db (CMRSS 0.2.25, NEWS entry written), not pushed and not
merged into main. A package check of that commit, in a clean copy without
the uncommitted tests of default_degrees(), gave 0 errors, 0 warnings, and
1 note, about the .git file of the clean copy itself. The uncommitted tests
of default_degrees() are tests/testthat/test-cmrss-default-degrees.R and
the changes to tests/testthat/test-cmrss.R. On 2026-12-14 Jake chose to
skip his own review of the code, and Claude ran devtools::check(): 1 ERROR,
0 WARNINGs, 0 NOTEs. The ERROR is the tests: 21 tests fail, all of them the
tests of default_degrees() in test-cmrss-default-degrees.R and
test-cmrss.R. The two warnings inside the tests are CMRSS's intended
warning about tied outcomes in electric_teachers. The code, written by an
agent on 2026-12-14 and uncommitted, is in R/exact_keys.R,
R/exact_compare.R, R/exact_whole_bits.R, R/exact_store.R, R/exact_order.R,
R/exact_query.R, and R/null_stats_cre.R, with changes in R/whole_sums.R and
R/CMRSS_CRE.R. gmp moved to Imports. All 13 tests in
tests/testthat/test-whole-number-polynomial-cre.R pass. devtools::test()
gives 178 passed, 21 failed, 4 skipped of 203 tests. All 21 failures are
the tests of default_degrees() in test-cmrss-default-degrees.R and
test-cmrss.R, which wait on code nobody has written yet. Jake decided that
supplied scores are read as their 15-significant-digit decimals (0.8 is
8/10), after Claude's earlier recommendation to add the stored numbers gave
3/45 where the scores on paper give 4/45. Null statistics supplied through
stat.null keep 0.2.24's 1e-9 for now, a question Jake set aside. Two small
items remain: the title of the test about degree 2.5 in
test-whole-number-cre-unchanged.R no longer states the decision, and
default_degrees() must round to two decimals, as the memo says, so the
ratio checks in test-cmrss-default-degrees.R need a looser tolerance. Jake
decided on 2026-12-14, after reading
memos/summary_degrees_that_are_not_whole_numbers.pdf: CMRSS computes each
transformed rank (r/(n+1))^(zeta-1) as a whole number (via the q-th root of
a whole number, with zeta rounded to two decimals) and keeps the
randomization p-value. gmp stays in Suggests for the tests. CMRSS may also
depend on gmp, with an option to use gmp or RIQITE's whole numbers in
pieces. The test of 60 digits of the largest transformed rank at n =
100,000 (memos/three_ways_to_add_scores_check/sixty_digits.py and its
output) passed with 50,000 treated units and failed with 1,000 or 100: most
drawn assignments then treat no unit among the top few hundred ranks. With
60 digits CMRSS would store their test statistics as 0. The tests in
tests/testthat/test-rounding-tolerance-cre.R use the word exact for
'without rounding error' and must be renamed (Jake reads exact in Fisher's
sense). After that come the six cases in which the recommendations in
Jake's deck do not say what cmrss() should do, one at a time, then the code
for the new values of zeta in cmrss(), whose tests are written and
uncommitted, and then a renv.lock for the paper's project. CMRSS 0.2.24 is
on main in both repositories. Also still open: which issue on
davidk91919/CMRSS to take up next (#5 to #11, #15).

## The memo on degrees that are not whole numbers (2026-12-13)

Jake has to choose what CMRSS does with polynomial scores whose degree is
not a whole number, such as the degrees 1.01 and 15.501 of the new default.
CMRSS 0.2.24 adds those scores with R's `+` and counts two test statistics
within 1e-9 of each other as equal. Five explanations in chat on 2026-12-13
each stopped Jake at a word he had not been given. So later that day Claude
wrote one memo with code that he can run, `memos/three_ways_to_add_scores.qmd`,
rendered to `memos/three_ways_to_add_scores.pdf`. Claude changed nothing in
the package and committed nothing.

In the memo we run one example as CMRSS 0.2.24 does it and with three
replacements. The example has 60 units with outcomes 1 to 60, two treated
units, and all 1770 assignments. The replacements are these.

1. CMRSS divides each score by `.Machine$double.eps`, rounds to a whole
   number, and adds the whole numbers.
2. CMRSS adds the fractions that R stores for the scores, without rounding.
   For this CMRSS would have to require gmp, or RIQITE would need a function
   that nobody has written.
3. CMRSS keeps R's `+` and uses a tolerance of `(degree + m) * eps` times
   the statistic, where `m` is the number of treated units. The memo calls
   this the small tolerance and derives it. R computes a score by dividing
   the rank by n + 1 and raising the result to the power degree - 1, and
   the power multiplies the rounding of the division by degree - 1. Claude
   first wrote `2 * m * eps`, which leaves that out, and the agent that read
   the memo measured stored scores 11 times `eps` from the scores on paper
   at degree 29.5. `score_rounding.R` in the check folder repeats the
   measurement.

Claude found the following. The scripts and their output are in
`memos/three_ways_to_add_scores_check/`.

- Claude took each of the 1770 assignments in turn as the observed one, at
  the degrees 1.01, 1.503, 2.472, 4.379, 8.128, 15.501, 29.5, and 1.5. The
  number of assignments that the test counts as at least as large as the
  observed one came from 120-digit arithmetic in Python. That makes 14,160
  comparisons. As CMRSS 0.2.24 counts, the number was above the test's in
  2124 of them and below it in none. With the whole numbers it was above in
  952 and below in 9. With the stored fractions it was above in none and
  below in 12. With the small tolerance it was above in 605 and below in
  none.
- Every number below the test's is at degree 1.5. The score of rank r is
  then sqrt(r) / sqrt(61), so ranks 1 and 36, ranks 4 and 25, and ranks 9
  and 16 have equal statistics on paper: 1 + 6 = 2 + 5 = 3 + 4. R rounds
  each score separately, and after that the whole numbers and the stored
  fractions no longer add to equal sums. A number below the test's makes the
  p-value too small.
- With 233 units, 164 treated, the eight degrees of the deck's rule, and
  100,000 drawn assignments, we count the same number with each of the three
  replacements. No two
  statistics are within the small tolerance of each other, and the whole
  numbers and the stored fractions put the assignments in the same order as
  R's sums do. So for an experiment of that size the choice changes no
  p-value. In the 60-unit example with two treated units it does.
- Claude recommended replacement 1 earlier that day and now recommends
  replacement 3, because of the degree 1.5 case, which the earlier memo
  (`memos/memo_degrees_that_are_not_whole_numbers_2026-12-13.md`) did not
  have.
- With a fourth way Claude counted what the test gives in all 14,160
  comparisons. In it we compare two assignments only on the ranks that one
  treats and the other does not, with the small tolerance. It is the column `unshared_ranks` of
  `every_assignment.R`. Nobody has worked out how CMRSS would do it for
  100,000 assignments of 164 treated units.
- The paper's analyses of completely randomized experiments
  (`code/cre_elec_teacher_run.R` and `code/cre_simulation_run.R`) use
  Stephenson scores with s = 2, 6, 10, and 30, which CMRSS 0.2.24 adds as
  whole numbers. So this choice changes no number in the paper. It changes
  what the new default of `cmrss()` returns.
- CMRSS adds the scores of each drawn assignment and then discards the
  assignment. The fourth way needs the assignments whose statistics are
  close to the observed one, so CMRSS would have to keep them or draw them
  again.
- The memo is six pages. The plan in this file had said at most two. An
  agent that had only the memo read the first draft as Jake would, and
  Claude changed the places where that agent stopped. Nobody but Claude has
  read the memo since those changes. A second agent had begun to read it
  when Jake wrote that the memo was taking too long, and Claude stopped that
  agent.

- Jake wrote that he would not read six pages and asked for a short
  summary and for more ways from agents answering as a mathematical
  statistician and as a numerical analyst. The summary is
  `memos/summary_degrees_that_are_not_whole_numbers.qmd`, rendered to PDF,
  under three pages. The two reports are in `expert_reports.md` in the
  check folder.
- Both agents proposed a sixth way, and Claude now recommends it. CMRSS
  reads the degree as a decimal fraction, so that 29.5 - 1 is 57/2, and
  leaves out the division by n + 1, which changes no comparison. The score
  of rank r is then a root of a whole number, and CMRSS computes it as a
  whole number with 128 more binary digits than the smallest score needs,
  by arithmetic on whole numbers alone. Ranks whose scores are multiples of
  the same root share one computed root, so sums that are equal on paper
  are the same whole number. The numerical analyst's prototype is
  `whole_roots.R` in the check folder, and Claude ran it on all 14,160
  comparisons: it gave the count on paper in every one. It needs gmp or
  root-finding code in RIQITE. Nobody has timed it inside CMRSS. At 100,000
  units and degree 50,000 a score would have about 250,000 digits, so the
  largest experiments need the small tolerance or a cap on the degree.
- The statistician also proposed whole-number default degrees from 2 up
  (2, 3, 6, 12, 26, 57, 116 for 233 units), which CMRSS 0.2.24 already adds
  without rounding. That would change the deck's rule, and Jake has not
  been asked.
- Whole numbers and exact sums of the rounded scores are each a rank test
  with scores that never decrease with the rank, so a count below the count
  on paper does not make the test reject a true hypothesis too often. It
  makes the p-value differ from the paper's.

How to work with Jake on the memo: when he quotes a sentence, Claude edits
the memo, renders it again, and answers in one line. Claude does not
explain in chat. Jake understood, before the memo, that counting money in
cents in place of dollars makes sums free of rounding.

## Owed after the RIQITE pull request (noted 2026-12-12)

Claude opened the RIQITE pull request on 2026-12-13, on Jake's word:
https://github.com/li-xinran/RIQITE/pull/2. So the work described here is now
due.

On 2026-12-13 Jake said yes to this order: begin with `pval_cre()`, and take up
the stratified code afterward. A session in this repository began the work
later that day. It wrote tests and no package code, and its notes are the
bullets below that carry the date 2026-12-13.

- The whole-number functions are not in RIQITE's `main`. They are on the branch
  `whole-number-rank-sums` of the fork `jwbowers/RIQITE`, commit `953192c`, and
  in `~/repos/RIQITE`. Luke Miratrix and Xinran Li have not answered the pull
  request. CMRSS's DESCRIPTION installs RIQITE from `li-xinran/RIQITE`. So Jake
  has to decide how CMRSS gets the functions before a merge: by installing
  RIQITE from the fork's branch, by waiting, or by keeping a copy of the
  functions in CMRSS. The branch stores each large whole number in several
  ordinary numbers, which the memo for Luke calls pieces. The pull request
  offers Luke and Xinran the R package gmp in place of the pieces. If they
  choose gmp, the functions' code will change, and perhaps their names.
- The branch exports `whole_scores()`, `as_whole()`, `whole_sums()`,
  `whole_compare()`, `whole_order()`, `whole_subtract()`, and `is_whole()`. Its
  tolerance helper is `tie_tolerance()`, not exported.
- Claude drafted `POINT.md` on 2026-12-13 and Jake chose "Use it as written".
  `CLAUDE.md` now loads it. Neither file is committed.
- On 2026-12-13 Claude reran both examples below in CMRSS 0.2.23 and got the
  same four p-values. Claude also ran CMRSS's tests with RIQITE at `54a3448`
  (this project's renv library) and with the branch at `953192c` installed in
  a scratch library: 0 failed, 796 passed, and 4 skipped both times. The memo
  `memos/memo_whole_number_functions_2026-12-13.md` has the code, these
  results, and the three ways CMRSS could get the functions.
- Jake decided on 2026-12-13: CMRSS depends for now on the forked RIQITE at
  `jwbowers/RIQITE`, and no RIQITE code is copied into CMRSS. He wants the
  corrections in CMRSS right away, not after the merge. DESCRIPTION's
  `Remotes:` line has not been changed yet.
- Claude committed the CMRSS work on the branch `whole-number-cre` on
  2026-12-13, on Jake's word. Jake then chose to have that branch merged
  into `main` and `main` pushed to his fork and to David Kim's repository,
  and Claude did both the same day. So `main` in both repositories is CMRSS
  0.2.24, and the commit that holds the code and the tests is `6d681c1`.
  The run of `R CMD check` that GitHub starts after a push then failed on
  both repositories before it ran a test. `.github/workflows/R-CMD-check.yaml`
  told GitHub to install RIQITE from `li-xinran/RIQITE`, and the installer
  stopped because DESCRIPTION says `jwbowers/RIQITE`. The build of the
  package website would also have published `POINT.md` as a page, so Claude
  cancelled both site builds. On Jake's word Claude corrected the two
  workflow files and pushed `main` to both repositories again the same day.
  The check workflow now takes RIQITE from DESCRIPTION alone and installs
  gmp, and the site workflow removes `POINT.md` before it builds. After
  that push (commit `5a42ef2`) `R CMD check` passed on both repositories on
  macOS, Windows, and three versions of R on Linux, and both site builds
  succeeded. The public site shows 0.2.24 and has no page for `POINT.md`. The RIQITE work is on the branch `whole-number-powers` of
  `jwbowers/RIQITE` (see below).
- Jake approved the tests on 2026-12-13, and Claude then wrote the code. The
  next step is Jake's review of the code. Claude has not run
  `devtools::check()`, because Jake's coding rules put his review first.
- Jake decided the following on 2026-12-13, in this order. CMRSS depends for now on the
  forked RIQITE and copies none of its code. This round covers polynomial
  scores. The function that builds `rank^(degree - 1)` goes into RIQITE, on
  a new branch of the fork that starts from the branch of pull request 2,
  so that the pull request does not change. RIQITE also gets a `c()` method
  that joins sets of whole numbers, on the same branch. gmp goes into this
  project's renv library and `renv.lock`. The exported `null_dist()`,
  `null_dist_multiple()`, and `min_stat()` go on returning ordinary
  numbers. Claude asks Jake again before pushing anything to the fork.
- In `~/repos/RIQITE` (version 1.0.2, commit `9fb3074`): `R/whole_power.R` holds
  `whole_power(x, power)`, and `R/whole_number_methods.R` holds the `c()`
  method. Their tests are `tests/testthat/test-whole-number-power.R` and one
  test added to `tests/testthat/test-whole-number-functions.R`.
  `devtools::test()` there gives 1123 comparisons with the expected result
  and none without.
- In CMRSS (version 0.2.24): the new file `R/whole_sums.R`
  holds every call to RIQITE's whole-number functions. It is 314 lines,
  above the 300 at which Jake asks to be consulted. `R/CMRSS_CRE.R` changed
  in `min_stat()`, `pval_cre()`, `comb_null_dist_cre()`,
  `min_p_multiple_rank_sum()`, `comb_p_val_cre()`, and
  `com_conf_quant_larger_trt()`. NEWS has an entry for 0.2.24.
  DESCRIPTION has gmp under `Suggests:` and `RIQITE (>= 1.0.2)` under
  `Imports:`.
- The tests are `tests/testthat/test-whole-number-cre.R` (10 tests of what
  the correction changes), `tests/testthat/test-whole-number-cre-unchanged.R`
  (8 tests of what it must leave as it is), and
  `tests/testthat/helper-gmp-reference.R`. With the new code
  `devtools::test()` gives 208 comparisons with the expected result in the
  two new files and none without. In the older files 796 give the expected
  result, none fails, and the same 4 skip. After Jake approved the tests
  Claude added three: a polynomial degree of 2.5, a matrix of null
  statistics that the user supplies, and Stephenson s above n keep ordinary
  numbers; a supplied `Z.perm` whose columns have unequal numbers of
  treated units keeps ordinary numbers; and 2500 drawn assignments, which
  is not a multiple of the 1000 that CMRSS draws at a time. Jake has not
  read those three.
- On the `electric_teachers` data, analysed as a completely randomized
  experiment with Stephenson s = 2, 6, 10, 30, `scale = TRUE`, and 10,000
  assignments, CMRSS 0.2.23 and the new code return identical limits for
  `set = "treat"` (164 limits) and `set = "all"` (233 limits), with `Z.perm`
  supplied and with assignments drawn from a seed. The limits for
  `set = "treat"` took 2.7 seconds in 0.2.23 and 3.4 seconds in the new
  code. One combined p-value with 100,000 drawn assignments took 0.9 and
  1.8 seconds. With a supplied `Z.perm` of 233 by 100,000, peak memory of
  the R process was 1029 MB in 0.2.23 and 1292 MB in the new code, and 978
  MB of each is the matrix and the making of it.
- Jake approved `devtools::check()` and the commit and push of the RIQITE
  branch on 2026-12-13, and accepted the length of `R/whole_sums.R`. He
  asked Claude to make sure the new code reproduces the paper's results, or
  to understand why not.
- Claude ran the paper's `code/cre_elec_teacher_run.R` (100,000 assignments)
  in scratch copies of the paper's project, which left the paper's
  repository untouched. With the packages in the paper's renv library
  (CMRSS 0.2.23, RIQITE at `54a3448`) all 15 rows of limits are identical to
  the saved `data/cre_elec_teacher_results.rds`. With CMRSS 0.2.24 and
  RIQITE 1.0.2 the three rows of CMRSS's combined limits are identical to
  the saved ones (164 treated, 69 control, 233 all). Of the 1864 limits
  that come from RIQITE (`ci_quantile()` and `method_chen_li()`), 52 differ:
  44 in about the 16th digit and 8 by 0.001, the step of the search. With
  RIQITE's `main` at `b45b820`, which has Luke's change and not the whole
  numbers, none of the 1864 differs from the saved ones. So the 52 come
  from the branch of pull request 2 and not from CMRSS.
- Claude has an explanation of the 52 limits and has not proved it. RIQITE
  finds a limit in two steps. It gives `uniroot()` a function of c that is
  positive where the test rejects c, and then it walks in steps of 0.001
  from where `uniroot()` stops. The branch of pull request 2 changed that
  function for whole numbers: it returns 1 where the test rejects and -1
  where it does not, and before it returned the statistic minus a
  threshold. `uniroot()` chooses its next c from the sizes of the values it
  gets, so it stops at another c and the walk starts from another place.
  The teachers' gains are recorded to two decimals. So every c at which a
  treated gain minus c equals a control gain is a multiple of 0.001. A walk
  that arrives at such a c from another start can differ in the 16th digit,
  and at a tie that digit decides whether the test rejects. All 52 limits
  are within 0.009 of a multiple of 10/3, and the gains are multiples of
  10/3 rounded to two decimals. Luke and Xinran have not been told that
  the pull request moves limits by one step on such data, and Jake has not
  decided whether to tell them.
- `devtools::check()` on 2026-12-13: RIQITE 1.0.2 gives 0 errors, 6
  warnings, and 4 notes, the same ten that `main` and the branch of pull
  request 2 give, and none of them mentions a file of this work. CMRSS
  0.2.24 gives 0 errors, 0 warnings, and 0 notes, with RIQITE installed
  from the fork. `POINT.md` is now in `.Rbuildignore`.
- On Jake's word Claude committed the RIQITE work as `9fb3074` on the
  branch `whole-number-powers` and pushed that branch to `jwbowers/RIQITE`.
  The branch of pull request 2, `whole-number-rank-sums`, is still at
  `953192c`. In CMRSS, DESCRIPTION's `Remotes:` line now reads
  `jwbowers/RIQITE@9fb3074c022c9937b2207caf4ced769e716065ee`, this project's
  renv library holds RIQITE installed from that commit, and `renv.lock`
  records it.
- Claude also ran the paper's `code/cre_simulation_run.R` in scratch copies
  of the paper's project, once with the paper's packages (CMRSS 0.2.23,
  RIQITE at `54a3448`) and once with CMRSS 0.2.24 and RIQITE 1.0.2. The
  saved `data/cre_simulation_results.rds` came from koelsch on 2026-10-20
  (commit `951bcef` of the paper's repository). It holds 25,000 limits for
  each of five methods: RIQITE with s = 2, 6, 10, 30, and CMRSS's combined
  test.
  - CMRSS's combined limits are identical to the saved ones in all 25,000,
    with either set of packages.
  - With the paper's packages on this Mac, RIQITE's limits for s = 6, 10,
    and 30 are identical to the saved ones. For s = 2, 3629 limits differ
    by more than 1e-6, by as much as 0.28, and every one of them is higher
    on the Mac. The search reports limits in steps of 0.001, so a
    difference below 1e-6 is rounding in the last digits and not another
    limit. Of the 250 medians that Figure 1 plots for s = 2, 67 differ
    by more than 1e-6, by as much as 0.0935. Commit `951bcef` already
    recorded this difference between the laptop and koelsch, without a
    cause.
  - With RIQITE 1.0.2 on this Mac, no RIQITE limit differs from the saved
    one by more than 1e-6, at any s, and no median does. Between 1678 and
    3442 limits at each s differ in about the 16th digit.
  - Claude infers the cause and has not tested it on koelsch. With s = 2
    the score of rank r is (r - 1)/99, so many assignments have sums that
    are equal on paper. RIQITE at `54a3448` adds those fractions as rounded
    numbers and compares the sums with a plain `>=`. On the Mac rounding
    leaves some tied assignments just below the observed statistic, the
    p-value is too small, and the limit is too high. Claude supposes that
    on koelsch the same sums round to equal numbers, because the limits
    saved there agree with the whole-number ones. Sums of whole numbers are
    the same on every machine. Claude did not run the simulation with
    RIQITE's `main`, so it is not known whether Luke's change alone does
    the same.
- Claude then ran the simulation a third way, with CMRSS 0.2.23 and
  RIQITE's `main` at `b45b820`, which has Luke's change and not the whole
  numbers. On the Mac no limit and no median differs from koelsch's saved
  ones by more than 1e-6, at any s. So Luke's change alone removes the
  difference between the Mac and koelsch at s = 2, and the whole numbers of
  pull request 2 are not needed for that. For the paper's project this
  means that recording RIQITE's `main` in `renv.lock`, in place of `54a3448`,
  makes Figure 1's s = 2 curve the same on both machines.
- The scripts and the result files of these runs are in
  `memos/whole_number_reproduction_2026-12-13/`. Claude left that folder
  out of the commits, because it holds 512 KB of result files and Jake has
  not said whether he wants them in the repository.
- In the 60-unit example, suppose no unit has an effect and take each of
  the 1770 assignments in turn as the observed one. For every p-value t
  that CMRSS 0.2.23 returns, the share of assignments whose p-value is at
  most t equals t. So CMRSS 0.2.23 does not reject a true hypothesis too
  often there, although its p-value of 75/1770 is not the Stephenson test's
  65/1770. The correction makes CMRSS carry out the test the paper defines.
- On 2026-12-13 Jake asked for a copy of RIQITE's vignette in which CMRSS's
  combined test does the analyses, with the degrees that the deck sent to
  Xinran on 2026-12-11 recommends, as a check of the code and of the rule.
  It is `memos/riqite_vignette_with_cmrss_2026-12-13.Rmd`, rendered to
  `.html` beside it, and neither is committed. The rule is written there as
  the function `deck_degrees()`: lowest degree 1.01, highest n/2, equal
  ratios of 2 * degree - 1 with the largest ratio that a correlation of
  0.98 allows. What the memo found:
  - On the teacher data, with 10,000 assignments and 90 percent confidence,
    the number of treated teachers with positive effects is at least 82 with
    the deck's eight degrees, 76 with the three degrees `cmrss()` uses by
    default (2, 12, 72), 88 with RIQITE at s = 6, and 59 with RIQITE at
    s = 2. The eight degrees one at a time give between 21 and 87.
  - On RIQITE's birth-month data (104,000 records, four distinct outcomes)
    the combined test with 16 degrees gives the p-value, the limit, and the
    range that RIQITE gives at s = 10. Five orders of the rows gave one
    answer.
  - None of the deck's degrees is a whole number, so none of these analyses
    ran the whole-number code of 0.2.24. They add scores as ordinary
    numbers and use the 1e-9 rule.
- Jake decided on 2026-12-13 that Luke Miratrix is not told about the two
  findings from the reruns of the paper's scripts. Luke is not a coauthor of
  the paper, and neither finding shows something about RIQITE that he does
  not already have. The findings concern the paper's own project. The
  RIQITE that the paper's `renv.lock` records, `54a3448`, gives an s = 2
  curve in Figure 1 on the Mac that differs from the one saved on koelsch.
  And a later RIQITE changes 8 of the 1864 RIQITE limits in the teacher
  analysis by 0.001. Which RIQITE the paper's project should record is a
  question for that project.
- Jake read the vignette memo on 2026-12-13 and decided two things. The plot
  of the limits has the limit on the horizontal axis and k on the vertical
  axis, as in the paper and in RIQITE, and the memo now draws it so. And
  `cmrss()` takes the deck's degrees as its default now, without waiting for
  Xinran. That change is not started.
- Jake does not accept that the deck's degrees, which are not whole numbers,
  add scores as ordinary numbers with the 1e-9 rule. The memo
  `memos/memo_degrees_that_are_not_whole_numbers_2026-12-13.md` shows when
  that rule goes wrong with the deck's degrees and gives three ways to
  replace it. With 60 units, the units of ranks 11 and 60 treated, and every
  assignment listed, CMRSS 0.2.24 returns 65/1770 at degree 15.501 where
  comparing the real numbers gives 55/1770. The rule's function also returns
  30.000000000000007 for 60/2, so a default in `cmrss()` has to pass n/2
  itself to get whole-number powers.
- Jake decided later on 2026-12-13 that the paper's project,
  `~/repos/combined_stephenson_tests`, records RIQITE from his fork on
  GitHub and the CMRSS that has the new default degrees. Nothing in that
  project has been changed yet, because that CMRSS does not exist yet.
- Claude wrote the tests for the new default,
  `tests/testthat/test-cmrss-default-degrees.R`, and no code. Jake then
  asked Claude to evaluate the tests, and Claude added five requirements.
  - The lowest correlation between a degree and the nearest degree of the
    set is at least 0.98, at 12, 233, and 1,000 units, for a set that starts
    higher because of ties, and for a stratum of 13.
  - With all 70 assignments of 8 units and no effects, the default combined
    test rejects at level t in at most a share t of the assignments.
  - The default does not depend on alpha or on the number treated.
  - The rule about the lowest outcome applies in each stratum.
  - `print()` reports the degrees readably.

  Six tests in `test-cmrss.R` that used the old default with polynomial
  scores now state the new one. The tests call two internal functions that
  do not exist yet,
  `default_degrees(n, highest = n / 2, tied_share = 0)` and
  `default_degrees_strata(nb, tied_share)`. Jake has not confirmed five
  choices that the tests make.
  - With strata `cmrss()` keeps the order that the deck calls "strata
    first" (`comb.method = 1`). So a stratum's highest degree is its size,
    and every stratum has the same number of degrees.
  - The lowest degree rises by the formula of slide 7 when many units share
    the lowest outcome, and with strata it does so in each stratum.
  - The correlation 0.98 is fixed and is not an argument of `cmrss()`.
  - `scores = "stephenson"` keeps the default of 2026-10-05.
  - The highest degree is n/2 itself, also when n is odd.

  No test yet says what p-value CMRSS returns at a degree that is not a
  whole number, because that depends on Jake's decision about such degrees.
  Rounding the deck's degrees of 4 or more to whole numbers was tried and
  set aside: the lowest correlation with the nearest degree falls to 0.978
  with 1,000 units, below the 0.98 that the rule promises.
- At Jake's request an agent then checked the tests for the new default
  independently, on 2026-12-13. `test-cmrss-default-degrees.R` now has 17
  tests, and 15 of them fail against the package as it is, which is what
  should happen before the code exists. In `test-cmrss.R` 6 of 21 fail for
  the same reason. The agent ran the tests against a throwaway version of
  `default_degrees()` and `default_degrees_strata()`, kept outside the
  package, and against 14 deliberately wrong versions of them. Each wrong
  version fails at least one test. The agent corrected four things.
  - The deck's notes print 22.5 for the sixth degree of the stratum of 100
    units on slide 19. The rule gives 22.553, and the script that draws the
    slide checks 22.6. The test now expects 22.6. The notes in the paper's
    repository still say 22.5.
  - The test of the sets of slide 19 compared an average over the eight
    degrees, so a wrong second degree passed. It now compares each degree.
  - The test that the default does not depend on alpha used alpha = 0.05
    and 0.10. The old default gives the same three degrees at both, so the
    old default passed the test. It now uses 0.05 and 0.01, where the old
    default differs.
  - One older test in `test-cmrss.R` gave the same p-value under the old
    and the new default. Its c changed from 1 to 1.5 so that it tells them
    apart.

  The agent added two tests and two expectations.
  - With strata, `cmrss()` computes the share of units at the lowest outcome
    within each stratum and not over all units.
  - Each stratum on its own would need some number of degrees to keep its
    ratio at or below 2.24. Every stratum gets the largest of those numbers,
    which is not always the number that the largest stratum needs.
  - With 40 percent of the units at the lowest outcome the lowest degree is
    1.05.
  - The lowest correlation is also at least 0.98 with 290 and with 1,452
    units, where the ratio is close to 2.24.
- The agent found six cases in which the deck's rule does not say what
  `cmrss()` should do. Jake has not been asked about any of them.
  - With `set = "control"` and `set = "all"`, `cmrss()` analyzes the control
    units on minus the outcome. The units with the lowest outcome then have
    the highest value of minus the outcome. The rule does not say whether
    the share of units at the lowest value is taken from the outcome or
    from minus the outcome. `set = "all"` is the default of `cmrss()`,
    and every test of the new default uses `set = "treat"`.
  - Slide 7 gives the lowest degree (1 + 1/log(1/b))/2 when a share b of
    the units have the lowest outcome. When every unit of a stratum has the
    same outcome, b is 1, log(1/b) is 0, and the formula divides by 0.
  - With 10 units and 9 at the lowest outcome, that formula gives a lowest
    degree of (1 + 1/log(1/0.9))/2 = 5.25. The highest degree is 10/2 = 5,
    so the lowest is above the highest.
  - In a stratum of 2 units with different outcomes, one unit of two is at
    the lowest outcome, a share of 0.5, so the formula starts every matched
    pair at 1.22.
  - In matched pairs every degree gives the sign test, so the three degrees
    that the rule gives each pair are three copies of one statistic.
  - The test of `print()` expects the words "from 1.01 to the size of the
    block" for a stratified experiment. Those words are false for a block
    whose set starts above 1.01 because of ties.

  The agent also noted that `vignettes/harm.Rmd` and the section "Choosing
  s" of `?cmrss` still describe the old default.
- Jake has also not been asked a seventh question. Should CMRSS warn, as
  RIQITE's branch does, when the 1e-9 rule joins statistics that differ by
  more than rounding can explain, in the cases that keep ordinary numbers?
- The paper's project still records CMRSS 0.2.23 and RIQITE at `54a3448` in
  its `renv.lock`, and nothing there has changed. When it moves to CMRSS
  0.2.24 it has to take RIQITE from `jwbowers/RIQITE` at `9fb3074` too. The
  same holds for the container image of the Campus Cluster and for
  koelsch.
- On 2026-12-13 Jake raised an idea for later. The code that draws
  assignments in chunks would go into `~/repos/fastperm`, CMRSS would call
  it, and Jake would propose it to RIQITE, whose `null_dist()` builds the
  matrix of every assignment. fastperm has no code that draws assignments
  yet. Its README lists that method, "Tier 3 (Monte Carlo ...)", as not
  implemented.
- The stratified round has to take one existing test into account.
  `test-perm-pvalue-correction.R` reads the source of `pval_comb_block()`
  and looks for the text `share_at_least(stat.null, stat.min)`. A change
  to that line has to update the test on purpose.
- The RIQITE session that wrote the note above has closed.
- Jake's coding rules apply: tests before code, and a pause for his review
  after the tests are written.

Jake asked on 2026-12-12 that this not be forgotten. As soon as the pull
request for whole-number rank sums in RIQITE is submitted, the same work is due here.
The evidence and the plan are in `~/repos/riqte-check/riqite_tie_memo.pdf` and
`~/repos/riqte-check/HANDOFF.md`.

- `pval_cre()` gives 75/1770 where the correct p-value is 65/1770 (60 units,
  Stephenson s = 10, units 11 and 60 treated, every assignment listed), and
  101/4950 where the correct p-value is 71/4950 (100 units, s = 30, units 31
  and 100 treated). The cause is the 1e-9 margin in `R/ties.R`: Stephenson
  statistics that differ can be closer than that.
- RIQITE will export functions that add and compare whole-number scores
  without rounding (`whole_scores()`, `as_whole()`, `whole_sums()`,
  `whole_compare()`, `whole_order()`, `whole_subtract()`). CMRSS should call them for completely
  randomized experiments, including for its polynomial and standardized
  scores.
- In stratified experiments the observed statistic comes from the HiGHS or
  Gurobi solver in rounded numbers, so sums without rounding cannot be used there as
  they stand. Jake is worried about keeping a margin there. Nobody has looked for
  a way around it.

Originally written 2026-04-26 after a paper-vs-code audit. Updated
2026-04-28 to reflect a repo move, David Kim's reply on item 1A, and
a follow-on finding that complicates David's reply. Updated 2026-05-12
to record CI infrastructure fixes and explicit skip markers for the
10 tests that needed to be revisited when David replied. Updated
2026-05-19 to record the closure of item 1A (treated-only convention
adopted; tests re-enabled in CMRSS 0.2.7) and scenario-(a) step 3
(`com_block_conf_quant_larger` wrapper audit; no bug; function
documentation added). Updated 2026-09-07 to record the merge with
`upstream/main`, the arrival of the revise-and-resubmit decision on the
paper, David Kim's step back from the project, and a verification that
the paper still reproduces from its pinned CMRSS commit. Rewritten at the
end of 2026-09-07 to cover a full day of work: three code changes, two of
them on `main` and one held on a branch. Updated 2026-09-09 to record
CMRSS 0.2.10 on `main`, the renumbering of the branch to 0.3.0 after both
had claimed 0.2.10, the merge of `main` into the branch, the `both` remote
that pushes to the fork and to David's repo in one command, and the fact
that the paper now installs CMRSS from David's account rather than from
the fork. Updated 2026-10-20 to record CMRSS 0.2.19 to 0.2.22, written
for the regret study's runs on the Campus Cluster. Read top to bottom.

## TL;DR for the next session (2026-10-20 onward)

This section covers CMRSS 0.2.19 to 0.2.22, written between 2026-10-14
and 2026-10-20, partly on the laptop and partly on koelsch. Everything
below it is older and still accurate except where this section says
otherwise. `KOELSCH_HANDOFF_2026-10-18.md` moved the work from the laptop to
koelsch on 2026-10-18. This section supersedes it.

### Why these versions exist

The regret study in combined_stephenson_tests
(`code/simulations/zeta_regret/`) runs `pval_comb_block()` with HiGHS on
the Illinois Campus Cluster. Four problems turned up in that run, and
each version fixes one of them.

    version  commit   problem
    0.2.19   751d829  Stephenson scores overflow to Inf when s is large
    0.2.20   abcf3a4  HiGHS presolve stops with a C++ error on some programs
    0.2.21   9a1b28a, one program fails with presolve on and off; separately,
             3d2c550, rounding decides ties between null draws and the
             16a7a2a  observed statistic
    0.2.22   1dbaf3b, the 0.2.21 bounds give a wrong "optimal" answer on
             0146cd5  other programs

### 0.2.19: Stephenson scores divided by the top score

choose(r - 1, s - 1) can exceed the largest double, about 1e308. With s = 500
that happens from n = 1,032 on, and every p-value came back NA. Scores
are now computed on the log scale and divided by the top unit's score,
so they run from 0 to 1, unless a method sets `divide_by_top = FALSE`.
Without strata no p-value changes. With strata of unequal size the test
changes, because each stratum's scores are divided by a different number.

### 0.2.20: a second HiGHS solve with presolve off

Presolve is the pass in which HiGHS simplifies a program before solving
it. On the cluster (Linux, x86-64, highs 1.14.0.2) it stopped with the C++
error "vector::reserve" in 16 of 180,000 replications in 20 strata of 50
units. A solve that stops with an error is now run again with presolve
off. No p-value that CMRSS returned before changes.

### 0.2.21: the tie rule, the bounds, and stopping on a failed solve

0.2.21 made three changes, each in its own commit.

- `9a1b28a` and `16a7a2a`: task 89 of the regret study (20 strata of 50,
  pattern 17, "the top fifth on a covariate gains") stopped with the C++
  error with presolve on and off, at replication 5541. With finite bounds
  on the variables that hold each statistic (eta_h) and their largest
  standardized value (theta), that program solves.
  `highs_com_bounds()` in `R/solvers.R` computes the bounds: each eta_h
  lies between the sum over strata of each stratum's smallest coefficient
  and the sum of its largest. Each bound is widened by 1e-6 relative and
  then by 0.001 more, because when a stratum's coefficients are all equal
  the two ends coincide and HiGHS failed on the nearly fixed variables.
  Jake chose the 0.001 on 2026-10-18.
- `3d2c550`: the tie rule, new file `R/ties.R`. The p-value is the share
  of null draws at or above the smallest value of the statistic under the
  hypothesis. That smallest value comes from a sum over the observed ranks
  or from an integer program. Each null draw comes from a sum over a
  permuted assignment. So values equal in exact arithmetic could differ in
  their last digits, and a plain `>=` left out a draw that came out lower,
  which made the p-value too small. Two
  numbers now count as equal when they differ by less than
  1e-9 * max(1, abs(observed number)). Jake chose that margin, not 1e-7,
  and one rule for every place below, on 2026-10-18:
  `pval_cre()`, both p-value lines of `pval_comb_block()`, the combined
  p-value of `comb_p_val_cre()`, the null draws' tail shares in
  `comb_null_dist_cre()` (which were 1 - 997/1000 where `pval_cre()`
  computes 3/1000), and, in both interval functions, the function whose
  root is a confidence limit. That last change makes each interval exclude
  a value of c exactly when the p-value at c is at or below alpha. A p-value from
  `pval_cre()` or `pval_comb_block()` can only rise, by at most the share
  of draws tied with the observed value. The combined p-value of
  `comb_p_val_cre()` can move either way.
- `16a7a2a` also changes what happens when HiGHS ends without an optimum.
  Through 0.2.20, `HiGHS_sol_com()` and `HiGHS_sol_stratum_com()` warned
  and used the objective anyway. Now `highs_objective()` stops with an
  error that suggests `opt.method = "LP_highs"` or `"ILP_gurobi"`. A
  simulation can set `options(CMRSS.solver_failure = "na")` to get an NA
  p-value with a warning. Jake decided this on 2026-10-18. The Gurobi
  functions do not check Gurobi's status, and 0.2.21 leaves them unchanged.

### 0.2.22: the bounds only after the unbounded solves fail

With the 0.2.21 bounds on every program, HiGHS returned with the status
"optimal" values that are not the minimum. In replication 1690 of the cell
in 20 strata of 50 where the gap between strata widens, HiGHS returned
0.9009 with the bounds and 0.2546 without them. The p-value fell from
0.5420, the value Gurobi gives, to 0.2830. A minimum that is too large
gives a p-value that is too small. Of the 6,120,000 p-values in the 18
cells of that design, 13 fell more than 10 of the 2000 null draws below
Gurobi's.

`highs_solve_presolve_fallback()` now tries up to four solves of the
combined program (`comb.method = 1`), in this order, and returns the first
that reaches an optimum:

    1. no bounds, presolve on      (0.2.20's first solve)
    2. no bounds, presolve off     (0.2.20's second solve)
    3. bounds, presolve on
    4. bounds, presolve off

A solve fails when it stops with an error or ends with a status other
than optimal. So a program that 0.2.20 solved to an optimum gets 0.2.20's
answer, and the program of replication 5541 still solves, at solve 3. When
all four fail, CMRSS stops with an error that lists each solve and why it
failed, or gives NA under `CMRSS.solver_failure = "na"`. The
within-stratum program (`comb.method = 2`, `HiGHS_sol_stratum_com()`) has
no bounded version, so it gets solves 1 and 2 only.

### Two existing tests changed

- `test-pval-cre.R` compared `pval_comb_block()` with RIQITE for Wilcoxon
  scores to 1e-6. That is the failure at `test-pval-cre.R:82` of issues
  #12 and #16. RIQITE's scores are ranks divided by n, so two of three
  null draws tied with the smallest rank sum, 598, came out as
  11.959999999999999 against 11.960000000000001. RIQITE compares with a
  plain `>=` and returns 770/1000. CMRSS now counts all three draws. The test
  now checks CMRSS against the count in whole numbers,
  `sum(rank_sum_null >= rank_sum_min) / nperm`, instead of against RIQITE.
  R-CMD-check on David's repository passed for `1dbaf3b` (0.2.22, run
  39275631147, 2026-10-19), so #12 and #16 can be closed. On 2026-10-20
  both were still open.
- `test-perm-pvalue-correction.R` holds a test that fails if someone adds
  the Phipson and Smyth correction (PLAN item 4A), (1 + count) / (1 +
  number of draws), without revisiting it. That test looked for the text
  `mean(stat.null >= stat.min)`. It now looks for
  `share_at_least(stat.null, stat.min)`. The tie rule adds nothing to the
  numerator or the denominator, so item 4A is still open.

### New tests

    test-tied-null-draws.R          7 tests: p-values and interval limits
                                    against counts in whole numbers
    test-highs-bounded-statistics.R 4 tests: the bounds contain every value,
                                    change no optimum, and solve the saved
                                    program (fixture highs_unbounded_failure.rds)
    test-solver-failure.R           4 tests: the error, the "na" option
    test-highs-solve-order.R        5 tests: the order of the four solves and
                                    the program of replication 1690
                                    (fixture highs_wrong_optimum.rds)

### Where the repositories stand, 2026-10-20

`davidk91919/CMRSS` and `bowers-illinois-edu/CMRSS` are both at `0146cd5`
(0.2.22). The koelsch session of 2026-10-18 to 2026-10-19 pushed 0.2.21
and 0.2.22. On 2026-10-20 Jake said that changes go to David's repository
by direct push, not by pull request, because the simulations on koelsch,
the laptop and the cluster install CMRSS from it.

Two facts matter when pushing from koelsch. First, `git fetch` over ssh fails
there when the tmux session's ssh agent is gone ("Permission denied
(publickey)"), and the remote-tracking branches then stay stale: on
2026-10-20 `origin/main` still read `abcf3a4` when GitHub was at
`0146cd5`. Check with
`git ls-remote https://github.com/davidk91919/CMRSS.git main`. Second,
`gh` is logged in through `GH_TOKEN`, so push over https:

    git -c credential.helper='!gh auth git-credential' push https://github.com/davidk91919/CMRSS.git main
    git -c credential.helper='!gh auth git-credential' push https://github.com/bowers-illinois-edu/CMRSS.git main

### Test status at 0.2.22

`devtools::test()` on koelsch, 2026-10-20, with the conda R
`mambaR461` (`~/miniforge3/envs/mambaR461/bin`, which is not on the
default PATH): 0 failures, 0 errors, 9 skips. Four skips are the
unwritten `perm_pvalue()` (PLAN item 4A). Five need Gurobi, and that R
does not have it. So the HiGHS-against-Gurobi checks in `test-solvers.R`
did not run here. `devtools::check()` on koelsch, 2026-10-20, with the vignette
built: 0 errors, 0 warnings, 0 notes.

On 2026-10-26, `devtools::test()` on the laptop, at `5259fe2` with R
4.6.1, HiGHS, and Gurobi, gave 0 failures, 712 passes, 4 skips, and 2
warnings. All four skips are tests of the unwritten `perm_pvalue()`.
Gurobi is installed on the laptop, so the tests that run only when Gurobi
is installed ran there, and none failed. They include the
HiGHS-against-Gurobi checks in `test-solvers.R` that koelsch skipped. Both
warnings come from tests on the `electric_teachers` data, where 29 of the
233 teachers share the outcome value 10. CMRSS warns there that it ranks
tied outcomes by their order in the data. Issue #5 tracks that behavior.

### What has been done in the paper repository

The koelsch checkout `~/repos/combined_stephenson_tests_koelsch` holds
this work, and its `HANDOFF_koelsch_2026-10-20.md` has the numbers.
`renv.lock` names CMRSS 0.2.22 (`5e34c39`), and `cluster_env.sh` runs the
image `jake_cluster-0.3p-5e34c39.sif` (`0c6cea5`). All 114 cells of the
rules study were rerun with 0.2.22 on the Campus Cluster with HiGHS, in
`ranks/rules_highs_0222` under
`/projects/illinois/las/pol/jwbowers/repos/combined_stephenson_tests/data/simulations/zeta_regret/`.
None has a missing p-value. Under 0.2.22 no stratified p-value is more
than 9 of 2000 null draws from Gurobi's. On 2026-10-20 the 114 files were
copied to `data/simulations/zeta_regret/ranks/rules_highs_0222` in the
koelsch checkout, and their md5 sums match the cluster's.

### Next, in order (from the paper repository's koelsch handoff)

1. Ask Jake the order of the next steps before drafting the memo.
2. Copy `ranks/rules_highs_0222` to the laptop.
3. Recompute Figure 1 and the completely randomized application with
   0.2.22.
4. Write the note in `Memos/xinran_applications_2026-10/memo.qmd` from
   those numbers. Jake reads it and sends it to Xinran.
5. Update the timing table in README section 8.8 of the regret study.
6. Decide whether `run_ranks_rules.R` sets
   `options(CMRSS.solver_failure = "na")`.
7. Fetch the CMRSS commits into the laptop's copy of CMRSS. This step
   was done on 2026-10-26, when the laptop's `main` was fast-forwarded to
   `5259fe2`.

`~/repos/combined_stephenson_tests` on koelsch (at `dbc23fa`) holds
koelsch's Gurobi run with CMRSS 0.2.19, in `ranks/rules`; treat it as
read only. The run that lazy-loaded CMRSS from its renv library (PID
1823983) had ended by 2026-10-20.

## TL;DR for the next session (2026-10-05 onward)

This section covers the work of 2026-10-04 and 2026-10-05, through CMRSS
0.2.18. Everything below
it is older and still accurate except where this section says otherwise.

### What Jake asked for

Four items from Jake's to-do list, all now written:

1. A formula and data frame interface that leaves the existing functions
   alone. This is `cmrss()`.
2. A vignette for people asking whether anyone could have been harmed by a
   treatment. This is `vignettes/harm.Rmd`.
3. A warning for binary outcomes, which Jake does not consider this package
   useful for. It became a warning for binary and heavily tied outcomes.
4. Suggestions from agents playing different kinds of users, filed as issues.

Later on 2026-10-05 he also asked for the README to install from the right
repository (#17), for plots of the bounds in the style of his slides (#18),
and for a p-value for the null hypothesis that no one was harmed, shown
both with `cmrss()` and with `comb_p_val_cre()` / `pval_comb_block()`
(#19). For that test, `cmrss(-y ~ z, quantile = 1, c = 0)`: no one harmed
means the largest effect on -y is at most 0.

### Pull requests on David's repository, all merged

All work went to `davidk91919/CMRSS` by pull request, because Jake wants
David's repository to stay current on every source file. Jake merged each
one; the permission classifier blocked the assistant's `gh pr merge`.

    PR   version  content
    #1   0.2.12   Z.perm / stat.null defects in SRE intervals
    #2   0.2.13   README examples, out-of-range k message
    #13  0.2.14   cmrss(), tie warning, default scores
    #14  0.2.15   harm vignette, HiGHS warnings, site workflow, handoff
    #17  0.2.16   README installs from davidk91919/CMRSS, not the archived repo
    #18  0.2.17   vignette plots of lower and upper bounds for every k
    #19  0.2.18   quantile = 1; vignette test of "no one was harmed"

As of 2026-10-05, `main` is at `e7de57c` (0.2.18) in both repositories, and
the site https://bowers-illinois-edu.github.io/CMRSS/ shows that version,
including https://bowers-illinois-edu.github.io/CMRSS/articles/harm.html.

The site is built from the fork's `main`, so after every merge on David's
repository the fork has to catch up:

    git fetch upstream
    git checkout main
    git merge --ff-only upstream/main
    git push origin main

The site build then takes about 15 minutes.

### Decisions Jake made

- Defects go on their own branch and are merged quickly, with substantive
  tests (#1 and #2).
- Issues are filed on David's repository, not the fork.
- The public pkgdown site is the fork's. David's repository has no Pages site,
  and that divergence is accepted for now.
- `cmrss()` design, decided one question at a time:
  - Strata go after a bar in the formula: `gain ~ TxAny | Site`.
  - The user gives a proportion of a group (`quantile = 0.9, set = "treat"`),
    and `cmrss()` converts it to the `k` each existing function expects and
    reports that `k`. `comb_p_val_cre()` counts `k` over all n units;
    `pval_comb_block()` counts it over the treated units only.
  - The user gives a vector `s` of score parameters. With Stephenson scores,
    an s above a block's size is lowered to that size.
  - `scores = c("polynomial", "stephenson")`, polynomial by default. Jake
    switched the default from Stephenson on 2026-10-05: polynomial scores
    are never 0, so they need no rule for small blocks, and the paper uses
    them for stratified designs.
  - Default s: three values, 2, round(sqrt(2 s_max)) and s_max, where
    s_max = min(floor(4 m / q_min), floor(n / 2)) and q_min is the smallest q
    with (m/n)((m - 1)/(n - 1))...((m - q + 1)/(n - q + 1)) <= alpha. The
    reasoning and both simulation tables are in the section "Choosing s" of
    `?cmrss`. Jake asked for that documentation to be detailed.
- The tie warning fires when the outcome takes exactly two values, or when
  one value is held by at least two units and by more than 5 percent of the
  units. It comes from `cmrss()` and from `comb_p_val_cre()`,
  `com_conf_quant_larger_cre()`, `pval_comb_block()` and
  `com_block_conf_quant_larger()`, with class `"cmrss_ties_warning"`.
  `cmrss()` gives it once per call.

### Why a warning and not a fix for ties

Every rank uses `rank(..., ties.method = "first")`, so a tie between a treated
and a control unit is broken by row order, and reordering the rows changes
results. Measured on 2026-10-04: a 0/1 outcome with 40 units gave p-values
from 0.39 to 0.93 across 20 row orders; `electric_teachers$gain` (29 of 233
teachers share one value) gave 0.66 to 0.80 across 10. Changing the rule is
PLAN.md item 2A and issue #5, and it would move the paper's numbers, so it is
held until the paper is published (see the 2026-09-10 section below).

### The two defects fixed in #1

`com_block_conf_quant_larger()` passed a caller's `Z.perm` unchanged to the
control bounds, which come from the relabeled experiment `(1 - Z, -Y)`; every
control bound on `electric_teachers` came back -Inf. It also took the critical
value at position `floor(null.max * alpha) + 1` using the argument `null.max`
rather than the number of simulated assignments it had, so a 2000-column
`Z.perm` with the default `null.max = 10^4` tested at level 0.50. Both are
fixed, and `set = "all"` now refuses `stat.null`. The paper's SRE scripts pass
neither `Z.perm` nor `stat.null`, so the submitted numbers do not move.

### Issues filed on David's repository

    #3   Z.perm / stat.null defect (closed by #1)
    #4   README defect (closed by #2)
    #5   row-order dependence with ties; held until publication
    #6   invalid inputs that return a number (CRE k = 0, NA in Y, set typo)
    #7   error messages that do not name the mistake; "dist.free" documented
         but the code accepts only "dis.free"
    #8   documentation promises "less / two-sided variants"; harm recipe
    #9   bare return vectors; bounds between attainable values
    #10  argument names, defaults and the meaning of k differ CRE vs SRE
    #11  examples inside \dontrun{}
    #12  R-CMD-check fails on Linux and Windows at test-pval-cre.R:82
    #15  HiGHS and Gurobi differ by tol on 2 of 233 Stephenson bounds
    #16  R-CMD-check fails on Windows and Linux at test-pval-cre.R:82;
         Jake declined loosening the test, so the checks stay red until #12

#12 matters before anyone trusts CI. On `main` since at least 2026-09-10 the
check fails on every platform but macOS, at one test comparing
`pval_comb_block` with RIQITE: 0.772 against 0.770 from the same 1000
permutations. The unconfirmed guess is that `pval_comb_block` compares
standardized statistics with `>=`, and rounding puts null draws that tie the
observed value on either side, differently by platform. A fix changes
reported p-values, so it is held with item 2A and 4A. Every PR's checks show this failure; it is not theirs (#16).

### Open questions

- Where the top of the s grid should stop in a completely randomized design.
  The rule s_max = 4 m / q_min rests on one diagnostic simulation: one
  outcome distribution, all-or-nothing effects, the null of no effect, not
  the quantile hypotheses. A proper simulation study was proposed and not
  run.
- Whether the best s depends on n. In two comparisons at fixed p and effect
  size it did not. If that holds generally, one set of s values serves blocks
  of different sizes.
- The cause of #15.
- Jake read the vignette through and declared it done on 2026-10-05. The
  sections added afterwards (#19) have had no cold read.

### Things a future session will get wrong

- `devtools::document()` here runs roxygen 7.3.3 while the package was built
  with 8.1.0. It rewrites NAMESPACE's `importFrom(stats, ...)` block, adds
  `RoxygenNote` to DESCRIPTION, and drops David Kim from
  `man/CMRSS-package.Rd`. After documenting, revert those three files and add
  any new `export()` or `S3method()` lines to NAMESPACE by hand.
- CMRSS is not installed in this project's renv library, so building the
  vignette or the site locally needs `devtools::load_all()` first, or an
  install into a temporary library.
- pkgdown 2.2.0 publishes every top-level `.md` file as a page whatever
  `.Rbuildignore` says. The site workflow therefore deletes AGENTS.md,
  CLAUDE.md, HANDOFF.md and PLAN.md from its checkout before building, and
  deploys with `clean: true` so the copies already online are removed.
- Version numbers: 0.2.12 to 0.2.18 belong to the pull requests above.
  The held branch `min-stat-breakpoints` is 0.3.0. Do not reuse a number.
- Jake's writing rules apply to every reply. He asked on 2026-10-04 for
  decisions one at a time, each self-contained with one example, for short
  replies, and for an HTML page in a browser when the material is long. Run
  `style_gate.py` on replies and `both-passes` on documents.

### Files changed, by pull request

- #1: `R/CMRSS_SRE.R` (wrapper and critical value), its Rd, NEWS, DESCRIPTION,
  `tests/testthat/test-sre-ci-user-null.R`.
- #2: `README.md`, `R/CMRSS_SRE.R` (k message, whole-number check), NEWS,
  DESCRIPTION, `tests/testthat/test-readme-examples.R` (runs every README
  chunk from a source checkout).
- #13: new `R/cmrss.R`, `R/cmrss_scores.R`, `R/cmrss_print.R`,
  `R/outcome_checks.R`; one `check_outcome_ties(Y)` line in each of the four
  user-facing functions; NAMESPACE (`export(cmrss)`,
  `S3method(print, cmrss)`); new Rd files; `tests/testthat/test-cmrss.R` and
  `tests/testthat/test-outcome-ties-warning.R`.
- #14: `vignettes/harm.Rmd`; DESCRIPTION (`VignetteBuilder: knitr`, knitr and
  rmarkdown in Suggests); `R/solvers.R` (`drop_tiny_entries()` removes
  constraint-matrix entries at or below 1e-9 before HiGHS, which ignored them
  and warned on every solve; bounds on `electric_teachers` are identical
  before and after); `tests/testthat/test-highs-tiny-coefficients.R`;
  `.Rbuildignore`; `.github/workflows/pkgdown.yaml`; this file.

- #17: `README.md`, `DESCRIPTION` (`URL`, `BugReports`), a test in
  `tests/testthat/test-readme-examples.R`.
- #18: `vignettes/harm.Rmd` (`plot_bounds()`, written out in the vignette).
- #19: `R/cmrss.R` (`quantile` may equal 1), its Rd, a test in
  `tests/testthat/test-cmrss.R`, `vignettes/harm.Rmd`.

### Test and check status at 0.2.18

`devtools::test()`: 358 pass, 0 fail, 4 skip (the four skips are the
unwritten `perm_pvalue()`, PLAN.md item 4A). `devtools::check()` with the
vignette built: 0 errors, 0 warnings, 0 notes. The two notes that every
earlier section of this file reports are gone, because of the new
`.Rbuildignore` lines.

## TL;DR for the next session (2026-09-10 onward)

Read this section first. It replaces the 2026-09-08 version below. That
older section still describes the 2026-09-07 work correctly, but three
version numbers and one statement about the paper went stale on
2026-09-09. Each is corrected where it appears, with the correction
marked, so the older text can still be read without misleading anyone.

### Two version numbers that are easy to confuse

Both `main` and the branch bumped 0.2.9 to 0.2.10 on separate days,
without either knowing about the other. The branch has since been
renumbered, and the two numbers now mean different things:

  - CMRSS 0.2.11 is `main` at `c5a8422`. It means the six newly exported
    building blocks and the recycling fix in `comb_null_dist_cre`, from
    `887c0b3`, plus the Gurobi thread option added on 2026-09-10.
  - CMRSS 0.3.0 is `min-stat-breakpoints` at `280cd6d`. It means the
    exact confidence limits found by binary search over breakpoints.

Anywhere in this file below this section that calls the exact confidence
limits "0.2.10", read 0.3.0.

### Where the repositories stand

Both branches are identical on the local clone, on `origin`
(`bowers-illinois-edu/CMRSS`), and on `upstream` (`davidk91919/CMRSS`):

    branch                 commit    version
    main                   c5a8422   0.2.11
    min-stat-breakpoints   280cd6d   0.3.0

`c5a8422` is the last commit that changed code on `main`, as of
2026-09-10. The head of `main` may sit above it, holding commits that
only rewrite documentation, and it will drift further as later sessions
write them. The paper installs a commit by name, so documentation
commits on `main` do not change what the paper runs. When you need to know what the paper runs,
read `RemoteSha` in the lockfile rather than the head of `main`.

`min-stat-breakpoints` is now on David's repo as well as the fork. Until
2026-09-09 it was on the fork only. Once it was published there, two
trees returning the same version number were visible to Xinran Li and to
anyone replicating, which is why the collision was fixed the same day. It
is also why that branch must not be rebased: rewriting its commits would need a
force push to a repository Jake shares with Xinran Li.

The branch is 4 commits ahead of `main` and 0 behind it.
`git rev-list --left-right --count main...min-stat-breakpoints` reports
`0	4`. Nothing on `main` is missing from the branch.

### Pushing to both repositories at once

A remote named `both` now exists. `git push both <branch>` sends to the
fork and then to David's repo, and prints one result block per
destination. `git push origin` is unchanged and still reaches the fork
alone.

The first attempt at this remote was configured wrongly, and a future
session will repeat the mistake if it rebuilds the remote. Adding any push URL
to a remote makes git ignore that remote's ordinary URL when pushing.
Naming only David's repo therefore left `both` pushing to David's alone
and silently skipping the fork. Both destinations have to be listed:

    git remote add both git@github.com:bowers-illinois-edu/CMRSS.git
    git remote set-url --add --push both git@github.com:bowers-illinois-edu/CMRSS.git
    git remote set-url --add --push both git@github.com:davidk91919/CMRSS.git

`git config --get-all remote.both.pushurl` must print two lines. The
fork is listed first so that a push rejected there stops before
reaching David's repo.

### What happened on 2026-09-09

`887c0b3` on `main` was authored at 14:21:12 and pushed to both remotes
within 16 seconds, before this session began. It exports `sort_treat()`,
`rank_score()`, `min_stat()`, `null_dist()`, `null_dist_multiple()` and
`comb_null_dist_cre()`, each with a runnable example, and it fixes a
recycling bug: `comb_null_dist_cre()` allocated its tail-probability
matrix at `ncol = nperm` while filling it from a null distribution
`ncol(Z.perm)` wide, and R recycled the values when those disagreed. The
fix reads the width from the null distribution,
`nperm = ncol(stat.null.mult)`.

`cf869ea` renumbered the branch from 0.2.10 to 0.3.0. Before it, two
trees differing by 260 insertions and 108 deletions across
`R/CMRSS_CRE.R`, `R/CMRSS_SRE.R` and `R/breakpoints.R` both returned
0.2.10 from `packageVersion("CMRSS")`. Three files carried the number
and all three moved: `DESCRIPTION`, the top heading of `NEWS.md`, and
the line in this file that introduces the exact-limits change. 0.3.0
rather than 0.2.11 because the confidence limits change, which is more
than a patch bump reports.

`280cd6d` merged `main` into the branch so the two stop diverging. Jake
asked for main's improvements to come across; merging rather than
rebasing was chosen because the branch is published in both
repositories. Two files conflicted, both bookkeeping rather than
statistics. `DESCRIPTION` kept 0.3.0, the later number. `NEWS.md` kept
both sections, 0.3.0 above 0.2.10, matching the descending order of the
rest of the file. `R/CMRSS_CRE.R` was the only source file both sides
had edited and git combined it without help.

### Test and check status

  - `main` at `c5a8422`: 281 passing, 0 failing, 4 skipped.
  - `main` at `887c0b3`: 270 passing, 0 failing, 4 skipped.
  - The branch before the merge: 257 passing.
  - The branch at `280cd6d`: 313 passing, 0 failing, 4 skipped. The 313
    is the union of the other two, because the merged tree carries both
    `test-exports.R` from `main` and `test-min_stat-breakpoints.R` from
    the branch.
  - All four skips in every case are `perm_pvalue()` from PLAN item 4A,
    which nobody has written yet.
  - `devtools::check()` on `280cd6d`: 0 errors, 0 warnings, 2 notes. One
    note lists `.lintr` and `.claude` as hidden directories, and
    `.claude` is not tracked in git at all, so check is reporting a
    directory on the local disk rather than anything in the package. The
    other lists `AGENTS.md`, `CLAUDE.md`, `HANDOFF.md`, `Makefile`,
    `PLAN.md` and `load.R` at the top level. Both notes are on `main`
    too and predate this work. Adding those files to `.Rbuildignore`
    would silence both. Jake did not ask for that and it was not done.

### What the paper installs, and where it fetches it from

This corrects the "Replication was checked, not assumed" section below,
which is now wrong on every particular.

`~/repos/combined_stephenson_tests/renv.lock` records CMRSS with
`Version: 0.2.10`, `RemoteUsername: davidk91919`, `RemoteRef: main`, and
`RemoteSha: 887c0b342900321c117b9325dada6a70d026fbfe`. Two of those name
a source and they are different kinds of thing. `RemoteRef` names a
branch, which moves whenever anyone pushes. `RemoteSha` names one
commit, which never moves. `renv::restore()` installs the commit.

Two consequences a future session must not forget. First, the paper
fetches from David's account, so any commit the paper needs has to reach
`davidk91919/CMRSS` and not the fork alone. Second, `renv::restore()`
keeps giving 887c0b3 after `main` moves on, and moving the paper forward
takes a deliberate `renv::snapshot()`.

Checked on 2026-09-09: `renv::status()` reports the paper consistent,
and the installed package matches the lockfile field for field, version,
sha and account.

Superseded by the above: the older claim that the lockfile pins CMRSS
0.2.5 at `1371f315` from `bowers-illinois-edu`. Commits `c66b995` and
`9933c12` in the paper repository moved the analysis onto the package
and archived `code/codes_20251026.R` on 2026-09-09.

### The recycling fix does not reach the paper's numbers

The fix is in the same version of the package that the paper installs, so
someone will ask this again. The bug needed a caller passing `Z.perm`
whose column count disagreed with `nperm`.

`code/cre_elec_teacher_run.R` is the only file in the paper that passes
both. There `nperm <- 10^5` and `Z.perm.shared <- assign_CRE(n, m,
nperm)`. Reading `assign_CRE`, its finite-`nperm` branch builds
`matrix(0, nrow = n, ncol = nperm)` and returns it unchanged, so it
returns exactly `nperm` columns every time. The two arguments therefore
agree at 10^5 and the condition the bug needs never held.
`code/cre_simulation_run.R` passes no `Z.perm` at all, so
`comb_null_dist_cre()` generates its own and the widths agree by
construction. Verified by reading the sources rather than by running
them.

### Left alone in the paper repository

None of this was touched, and all of it is Jake's to judge:

  - Uncommitted changes to `Reviews/revision_planning_memo.md` (1757
    lines changed), `HANDOFF.md`, and `.gitignore`.
  - Nine `.rds` result files and three PDFs sitting untracked and
    unignored in `data/` and the repository root. The staged `.gitignore`
    change covers `data/applications/*/raw/` and `OtherData/` instead.

### When the held-back changes may be used

Jake decided on 2026-09-09 that `min-stat-breakpoints` will not be used
until the current paper is published. That is a longer hold than the
2026-09-07 wording below, which released the branch once the submitted
numbers had been reproduced and recorded. Reproducing those numbers is
still the near-term task. Publication is what reopens the question of
merging.

The same hold covers PLAN item 4A, the Phipson and Smyth correction,
for the same reason: it moves every p-value by about `1/null.max`.

One consequence for the paper. Because `main` will not receive either
change before publication, reinstalling CMRSS from `main` cannot move a
published number in the meantime. `renv::install("davidk91919/CMRSS")`
followed by `renv::snapshot()` is therefore safe while the hold lasts,
and stops being safe the day either change merges.

`main` is CMRSS 0.2.11 at `c5a8422`. An earlier version of this
paragraph said its R code was unchanged from `887c0b3`, and on
2026-09-10 that stopped being true: `c5a8422` adds a Gurobi thread
option, which the other session pushed with Jake's approval. The
conclusion above still holds, and for a stronger reason than "nothing
changed". The option is unset by default, so a caller who does not set
it gets exactly the behaviour of `887c0b3`, and `Threads` is a resource
setting rather than a modelling one:
`tests/testthat/test-gurobi-threads.R` compares a capped solve against
an uncapped one drawn from the same seed and finds them identical.

Jake said on 2026-09-10 that the files behind the submitted numbers are
frozen and that work which changes numbers can begin. Whether that also
releases `min-stat-breakpoints` and the Phipson and Smyth correction is
his to say, and he has not said it here.

Nothing in the CMRSS repository is uncommitted or unpushed. Both
branches are clean and identical on both remotes.

## TL;DR for the next session (2026-09-08 onward)

Read this section first. It replaces the morning-of-2026-09-07 version.
Everything below it is older and is kept for forensic context only.

### The one constraint that governs everything

The paper is at revise-and-resubmit. Jake's requirement, in his words, is
to reproduce the results as submitted, exactly, before making any
revision. So the question to ask about any proposed change is not
"is it correct?" but "has the replication run happened yet?"

Nothing has been reproduced yet. Until it has, do not merge the
`min-stat-breakpoints` branch, and do not run `renv::snapshot()` or
`renv::update()` in `~/repos/combined_stephenson_tests`, either of which
would move the recorded CMRSS commit off the one the submitted numbers came
from and destroy the reference point. (Corrected 2026-09-09: that commit is
no longer `1371f315`. The lockfile now records `887c0b3`, and it fetches from
`davidk91919`. See the 2026-09-10 section above.)

### Where the repositories stand

`main` is at CMRSS 0.2.9 (corrected 2026-09-09: now 0.2.10 at `887c0b3`)
and is identical on the local clone, on `origin`
(`bowers-illinois-edu/CMRSS`), and on `upstream` (`davidk91919/CMRSS`).
David Kim's repo remains the canonical home by Jake's decision, even
though David has taken an industry job and stepped back; the active
authors are Jake and Xinran Li. Jake has `push: true` on David's repo and
no branch protection exists there, so he can push directly or merge his
own pull request without David acting.

The branch `min-stat-breakpoints` is on `origin` and deliberately not on
the canonical repo. It sits two commits above `main` and holds the one
change that moves published numbers. (Corrected 2026-09-09: Jake had it
pushed to the canonical repo as well, and after merging `main` into it the
branch sits four commits above `main` at `280cd6d`.)

### What happened on 2026-09-07

The day started with the fork 13 commits ahead of David's repo and 1
behind. The merge is `b198562`, whose second parent is David's `b67c935`.
That commit changed one line of `tests/testthat/test-pval-cre.R` from
`k <- floor(0.8 * n)` to `k <- floor(0.8 * m)`. Our version of that file
was kept, because David fixed the CMRSS side of the comparison and left
the RIQITE side alone. RIQITE tests the all-units null `H_{k,c}` of
`main.tex` eq:H_kc (line 510, `k` in `1..n`) while CMRSS tests the
treated-only `H_{k,c}^treat` of eq:H_kc_t (line 459, `k` in
`1..n_treat`), and the translation is `k_C = k_R - n_control`. At
`n = 50`, `m = 25`, passing `k = 20` to both leaves RIQITE's constraint on
the treated units vacuous, so RIQITE returns exactly 1.00000 against
CMRSS's 0.77923 and 0.71548, failing the test's 0.01 tolerance by 0.22 and
0.28. The derivation is in `b198562`'s commit message.

Three code changes followed, all growing out of one observation about
`min_stat` (`R/CMRSS_CRE.R:253-281`): it chooses which treated units the
null exempts by outcome rank, through `sort_treat`, which never reads the
threshold `c`.

Two of the three are on `main` and change no number.

  - 0.2.8, `min_stat_path()`. `comb_matrix_block` needed `min_stat` at
    every exempt count from 0 to `m_b` and made `m_b + 1` separate calls,
    each re-running a full `rank` over the same block. All those values
    come from one ranking, because the exempted units are the treated
    units with the largest ranks: nothing remaining has an exempted unit
    below it, so every remaining rank is its original shifted up by the
    exempt count, and the exempted units occupy the lowest ranks and are
    all treated, so they contribute a fixed partial sum of the scores.
  - 0.2.9, PLAN item 1B, closed as redundancy rather than a bug.
    `comb_matrix_block_stratum` enumerated `0:n_b` where the index counts
    treated units and so stops at `m_b`. The columns past `m_b` repeated
    the `m_b` column's statistic while carrying a larger index into the
    stratum solver's budget constraint, so no optimal solution used one.

Together these took one confidence interval on the 200-unit design of
`memos/memo_cmrss_reuse_2026-09-07.qmd` from 21.8 seconds to 9.5, with
identical answers.

The third change is on the branch and does move numbers.

  - 0.3.0, exact confidence limits (renumbered from 0.2.10 on 2026-09-09,
    because `main` had taken 0.2.10 independently).
    `com_block_conf_quant_larger_trt`
    located each limit with `uniroot` and then a walk in steps of `tol`,
    so a limit was accurate only to `tol`. The combined statistic is a
    step function of `c` whose jumps lie only at the within-block
    differences `Y_i - Y_j` between a treated `i` and a control `j`, so
    the limit is found exactly by a binary search over those.

Two things about that change a future session needs. First, the search
must never evaluate exactly at a breakpoint. There `Y_i - c` equals `Y_j`
and `ties.method = "first"` at `R/CMRSS_CRE.R:278` resolves the tie by
position in the input vector, so the statistic there follows unit
ordering rather than the data; on the 12-unit test block the value at a
breakpoint matches the interval below it 18 times and the interval above
it 18 times. `interval_probes()` therefore supplies a point strictly
inside each interval. Second, every limit moved down, by 0.016 to 0.044
at `tol = 0.05`. Down means the old intervals were slightly too narrow,
excluding thresholds the test does not reject. This is a correctness fix,
not a speed one, and it is the reason the branch is held back.

### Replication was checked, not assumed

Superseded 2026-09-09. What follows was true on 2026-09-07 and is kept for
the forensic record. The lockfile now records CMRSS 0.2.10 at `887c0b3` from
`davidk91919`, as the 2026-09-10 section above sets out.

`~/repos/combined_stephenson_tests/renv.lock` pins CMRSS 0.2.5 at commit
`1371f315` from `bowers-illinois-edu/CMRSS`, and that commit is still
fetchable, so the April archive-and-recreate of that repo did not break
the pin. Between `1371f315` and `main` as of 0.2.7 the only executable
change anywhere in `R/` was the six-line range check on `k` inside
`pval_comb_block`, and the paper's four run scripts call
`com_block_conf_quant_larger` and `com_conf_quant_larger_cre` and never
`pval_comb_block`, so that guard is unreachable from the paper's code
path. This closes scenario-(a) step 5 as verified rather than deferred.

`code/sre_simulation_run.R` calls `library(gurobi)`, so reproducing the
SRE simulation needs a live Gurobi license.

### Gurobi is now installed on Jake's machine

It cannot come from CRAN, so `renv` will not restore it and the tests
still gate on `solver_available("gurobi")`. With it present the suite
runs 257 tests instead of 245, and the twelve that come back include the
HiGHS-against-Gurobi equivalence checks in `test-solvers.R`. Those pass
on every code path changed on 2026-09-07.

### Open items

  - PLAN item 4A, the Phipson and Smyth correction. `pval_comb_block`
    computes `mean(stat.null >= stat.min)`, which returns exactly 0 when
    no draw reaches the observed statistic. The corrected form is
    `(1 + sum(stat.null >= stat.min)) / (1 + null.max)`. Tests are
    written and four of them skip until `perm_pvalue()` exists; the fifth
    is a tripwire asserting the uncorrected expression is still there, so
    the change cannot be made silently. Gated: it moves every p-value by
    about `1/null.max`. The paper is at
    `references/Phipson_Smyth_2010_permutation_pvalues.pdf`.
  - The `min-stat-breakpoints` branch, waiting on the replication run.
    When it goes, a pull request against David's repo is the better route
    than a direct push, because it gives the numerical change a page with
    the before-and-after on it. Jake can merge it himself.
  - `com_block_conf_quant_larger_trt` still indexes by the all-units `k`
    (`p <- n - k`) while `pval_comb_block` uses the treated-only `k`.
    Numerically equivalent by the translation above. Refactoring it is
    scenario-(a) step 4 and remains deferred, at Jake's discretion.
  - The remaining PLAN items are in the menu at the bottom of this file,
    with the gating rewritten for the R&R.
  - Reading the reviews themselves has not started.
    `~/repos/combined_stephenson_tests/Reviews/` holds a
    `response_to_reviewers.tex`.

### On writing for Jake

Two corrections he made on 2026-09-07 that a next session should carry.
He stopped at a closing sentence whose point depended on him unpacking it
and asked whether the style-audit judgment pass was being run at all, not
just the scanner; the scanner is a word list and cannot catch an aphorism.
And he said the writing became hard to follow at the point where git
operations started being reported at the same weight as findings. Report
what was found; keep the mechanics brief.


## TL;DR for the next session (2026-05-20 onward)

Item 1A is closed. Treated-only convention adopted; 10 previously
skipped tests are unskipped and passing; the cross-validation against
RIQITE uses the `k_R = k_C + (n - m)` translation under a shared
`Z.perm`. `com_block_conf_quant_larger`'s `set = "all"` and
`set = "control"` paths were audited against `main.tex` and found
correct; tests and function documentation are in place.
`devtools::check()` is clean (0 errors, 0 warnings, 2 pre-existing
repo-hygiene NOTEs). `main` was at `99af2eb` when this paragraph was
written and has moved several times since; the 2026-09-08 section at the
top of this file has the current state. Working tree should be clean.

The older "paused indefinitely" framing below is stale.
The 2026-04-28 section and several below it describe a state of
waiting for David Kim's reply on item 1A. That wait is over and the
resolution is recorded in the 2026-05-19 update. Read those older
sections only for forensic context, not for next-step guidance.

Paper status, as written on 2026-05-19 and now superseded: the
manuscript was under review, and the risk posture was to avoid
numerical-output changes until the R&R signal arrived. It has arrived.
See "The paper is at revise-and-resubmit" in the 2026-09-07 section
above for the constraint that replaces it.

**The "Suggested next session opening" section at the bottom of this
file is up to date** (rewritten 2026-05-19). Start there.

## Update 2026-05-19: item 1A closed (treated-only convention; 0.2.7)

The "paused indefinitely" status described below is over for item 1A.
Jake confirmed the resolution: `R/CMRSS_SRE.R:1034` (`p <- m - k`)
is correct, `pval_comb_block` tests the treated-only hypothesis
`H_{k,c}^treat` with `k in 1..sum(Z)`, and CMRSS and RIQITE must
return the same p-values when called consistently. The 10 skipped
tests have been re-enabled.

What was changed in 0.2.7 (uncommitted at the time of this update;
see `git status` for the staged set):

1. `R/CMRSS_SRE.R`: `pval_comb_block` roxygen and example rewritten
   to document the treated-only convention. Stale `# p <- N - k`
   comment removed.
2. `man/pval_comb_block.Rd`: regenerated by `devtools::document()`.
3. `DESCRIPTION`: version 0.2.6 -> 0.2.7.
4. `NEWS.md`: 0.2.7 entry describing the documentation and test
   changes.
5. 10 test sites previously marked
   `skip("Pending k-convention resolution; ...")` had the skip
   removed and their `k` formulas converted from the all-units
   convention (`floor(0.8 * N)`, `floor(0.9 * n)`, etc.) to the
   treated-only convention (`floor(0.8 * s * m)`, `floor(0.9 * sum(Z))`,
   etc.).
6. 4 additional gurobi-gated sites in `test-solvers.R` (lines 119,
   257, 367, 439) had the same latent k-convention bug; their `k`
   formulas were updated in the same pass so they will pass on a
   machine with Gurobi.
7. The two RIQITE cross-validation tests (`test-pval-cre.R` and the
   second `test_that` in `test-pval_scre.R`) were rewritten to:
   - Pre-compute a shared `Z.perm` matrix and pass it to both packages
     (via `RIQITE::null_dist` and `com_null_dist_block`).
   - Apply the LP-equivalence translation
     `k_R (RIQITE all-units) = k_C (CMRSS treated-only) + (n - m)`.
   - Assert agreement at `tolerance = 1e-6`.

   Reason the translation is needed: `H_{k_R,c}` (RIQITE all-units)
   and `H_{k_C,c}^treat` (CMRSS treated-only) are different
   hypotheses, but their LP minima for the rank-sum statistic coincide
   under that translation because controls' xi does not enter `Z*xi`
   in the test statistic. Freely assigning all `(n - m)` controls to
   `xi = c` absorbs `(n - m)` of RIQITE's all-units constraint slack,
   leaving exactly `k_C = k_R - (n - m)` treated units constrained. The
   test verifies this with `diff = 0` across multiple `k` values when
   the permutation set is shared.
8. `tests/testthat/test-pval-comb-block-p-convention.R` header trimmed:
   the "inversion sibling uses `p <- n - k`" note was removed; the
   `com_block_conf_quant_larger_trt` reconciliation is now tracked
   only in PLAN.md and the "Still open" list below.

`devtools::check()` on the result: 0 errors, 0 warnings, 2 NOTEs.
Both NOTEs are pre-existing repo-hygiene items (hidden files like
`.lintr`, `.claude`; non-standard top-level files like `HANDOFF.md`,
`AGENTS.md`, `CLAUDE.md`, `PLAN.md`, `Makefile`, `load.R`).
`devtools::test()`: 135+ pass, 4 skip (all gurobi-gated; no
k-convention skips remain).

### Scenario-(a) step 3 closed 2026-05-19 (no functional bug)

The `com_block_conf_quant_larger` `set = "all"` and `set = "control"`
paths were audited against `main.tex` (eq:H_kc_t, eq:H_kc_c, paper
lines 459-466, 479, 502, 940, 948-950). Finding: the wrapper is
mathematically correct.

- Under the swap `Z <- 1 - Z, Y <- -Y`, individual effects are
  preserved via the relabeling
  `tilde_tau_treat(k) = tau_control(k)` (paper line 479). The
  swap-space lower CIs returned by
  `com_block_conf_quant_larger_trt(1 - Z, -Y, ...)` are *directly*
  lower CIs on `tau_control(k)` in the original problem -- no sign
  flip or index reversal is needed. My earlier suspicion that the
  wrapper was returning "negated upper bounds" was wrong; I was
  thinking of the swap as `tilde_tau = -tau`, but the correct
  potential-outcome bookkeeping (`tilde_Y(1) = -Y(0)`,
  `tilde_Y(0) = -Y(1)`) leaves `tilde_tau = tau` unchanged.
- `set = "all"` is the Bonferroni pool from paper line 502: it calls
  the treat and control branches at `alpha/2` each, sorts, and
  returns. The user's `alpha` is the joint coverage level
  (1 - alpha simultaneous coverage), consistent with paper line 950.

Work finished in this pass:

- New file `tests/testthat/test-com_block_conf_quant_larger-sets.R`
  with 4 `test_that` blocks (9 assertions). Pins length and type,
  pins `set = "control"` equals direct `_trt(1 - Z, -Y, ...)` with
  the correct slice, pins `set = "all"` equals
  `sort(c(treat_branch, control_branch))` at `alpha/2` each, pins
  the Bonferroni alpha split. All checks use `set.seed` paired
  calls so the RNG consumed for the null permutations is identical
  between the wrapper call and the manual replication; equality is
  exact (`tolerance = 1e-6`), not MC-tolerant.
- Function documentation on `com_block_conf_quant_larger_trt`
  expanded with `@details` explaining (i) the all-units convention
  (`p <- n - k`), (ii) the validity-theorem equivalence to
  `pval_comb_block`'s treated-only convention under the translation
  `k_R = k_C + (n - m)`, (iii) the swap semantics for the control /
  all branches. Internal function only, no exported-symbol change,
  no version bump.

### Still open from the larger scenario-(a) audit

1. **`com_block_conf_quant_larger_trt` at `R/CMRSS_SRE.R:1171, 1234`
   still uses `p <- n - k` (all-units).** Now correctly *documented*
   as the all-units convention with the LP-equivalence note. But
   the asymmetry with `pval_comb_block` (treated-only) remains a
   maintenance hazard. Optional refactor: change `_trt` to take
   treated-only `k` internally and update the wrapper's slicing
   accordingly. Functionally equivalent; risk is that any
   downstream caller of `_trt` (which is `@keywords internal` but
   still callable) would break.
2. **Paper experiment scripts in
   `/Users/jwbowers/repos/combined_stephenson_tests/code/`.** Per
   the original audit, the scripts call only the wrapper
   `com_block_conf_quant_larger` and `com_conf_quant_larger_cre`,
   not `pval_comb_block` directly. With the wrapper now confirmed
   correct, paper-side numbers are unaffected. Audit is low
   priority; defer.

Other items still in PLAN.md (1B, 2A, 2B, 2C, 3A-3F) are unchanged
by this session. With item 1A closed, item 2B (default `comb.method`
flip from 1 to 2) is now unblocked.

## Update 2026-05-12: CI now runs on push (10 tests skipped pending David)

The substantive pause described below is unchanged. What changed
today is that GitHub Actions is now wired up properly on
`bowers-illinois-edu/CMRSS`, and the 10 tests blocked by item 1A
carry explicit skip markers so future-Jake can find them with a
single grep when the conversation with David resumes.

What was broken: push events on `main` were not triggering any
workflows. The pkgdown site had been deployed by hand from
`davidk91919/CMRSS` to `gh-pages` rather than by CI. Root cause was
a UI-only "I understand my workflows, go ahead and enable them"
gate that had never been clicked at the repo Actions page. The API
reported workflows as `state: active` regardless, so this was not
visible from `gh`.

What was changed:

1. Jake clicked the enable gate in the browser; the org Actions
   policy was confirmed as "Allow all actions and reusable
   workflows."
2. `workflow_dispatch:` added to `.github/workflows/R-CMD-check.yaml`
   so manual triggers work (parity with pkgdown.yaml). Commit
   `a3b62dd`.
3. `any::highs` added to `extra-packages:` in R-CMD-check.yaml.
   Without it, `dependencies: '"hard"'` skipped highs (in Suggests)
   and `get_default_solver()`'s example aborted with
   "No solver available." Commit `ebebfa5`.
4. Ten tests `skip()`'d with the message
   `"Pending k-convention resolution; see PLAN.md item 1A and commit 53001b0"`.
   These are the same ten test sites flagged in commit `53001b0`'s
   message; their `pval_comb_block` calls use the "all-units k =
   floor(0.8 * N)" convention, which the guard at
   `R/CMRSS_SRE.R:1034` rejects. Commit `108745d`.

Skipped tests, by file and `test_that` header line:

- `tests/testthat/test-CMRSS_SRE.R` (5): lines 136, 182, 319, 352,
  407.
- `tests/testthat/test-pval_scre.R` (2): lines 6, 58.
- `tests/testthat/test-pval-cre.R` (1): line 8.
- `tests/testthat/test-solvers.R` (2): lines 57, 199.

Current matrix result: 5/5 OS configs pass
(macos-latest, windows-latest, ubuntu-latest devel/release/oldrel-1).
The pkgdown workflow rebuilds the site on every push to `main` and
deploys to `gh-pages`, so manual `pkgdown::deploy_to_branch()` is no
longer required.

When David replies and item 1A is resolved, find these tests with:

```
grep -rn "Pending k-convention resolution" tests/testthat/
```

Remove the `skip()` line at the top of each affected `test_that`
block. If the resolution is "tests are wrong, the guard is right,"
also adjust each test's `k = floor(0.8 * N)` to a value within
`1..sum(Z)`. If the resolution is "guard is wrong, tests are right,"
remove the guard at `R/CMRSS_SRE.R:1034` and the dedicated tests in
`tests/testthat/test-pval-comb-block-p-convention.R`.

## Current state (2026-04-28, still applies)

Work is **paused indefinitely**, awaiting David Kim's reply on a
follow-up question. Jake's framing in the Slack draft is "tackle this
after the dissertation is submitted," so the pause may run weeks or
months. A fresh Claude picking this up should not assume the pause is
short.

The two commits from this session are pushed to
`bowers-illinois-edu/CMRSS` (a fork of `davidk91919/CMRSS`):

```
53001b0 Validate k in pval_comb_block; record David's reply on item 1A
a3d09fa Add renv-based dependency management for R 4.6.0
```

The Slack follow-up message to David is drafted at
`/tmp/slack_to_david_followup.md` (not in the repo). Jake has edited
it; the version on disk is the one to send. As of this write Jake had
not yet sent it. When the next session starts, check whether the file
still exists, whether David has replied (Slack is the channel, not
email), and update the file or this handoff accordingly.

## Repo layout (post 2026-04-28 move)

The package's canonical home is now `davidk91919/CMRSS`. Prior to
2026-04-28 it was at `bowers-illinois-edu/CMRSS`; that org repo was
mirror-pushed to David's account, renamed to
`bowers-illinois-edu/CMRSS_archive`, and archived (read-only). An
`archive` tag and `archive` branch on the archive repo mark the
pre-move HEAD `f2703fb` for posterity.

`bowers-illinois-edu/CMRSS` was then re-created as a fresh GitHub fork
of `davidk91919/CMRSS`. The local clone at
`/Users/jwbowers/repos/CMRSS_jake` has:

- `origin` -> `git@github.com:bowers-illinois-edu/CMRSS.git` (the org fork)
- `upstream` -> `git@github.com:davidk91919/CMRSS.git` (David's canonical)
- `main` tracks `origin/main`

Standard fork workflow: branch off `main`, push to `origin`, open PRs
against `upstream/main`. Pull David's work with
`git fetch upstream && git merge upstream/main`.

## The open question for David (item 1A, second pass)

David replied earlier on 2026-04-28 that line `R/CMRSS_SRE.R:1034`
(`p <- m - k`, introduced in his commit `762c4d08` on 2025-12-18) is
correct as code. He said the bug is in the documentation -- the
docstring claiming "k between 1 and n" -- and that he would fix the
docs upstream. Item 1A in `PLAN.md` was marked resolved at that point.

Subsequent investigation in the same session turned up a stronger
signal that complicates David's reply:

- `tests/testthat/test-pval-cre.R:43-56` cross-validates
  `CMRSS::pval_comb_block` against `RIQITE::pval_quantile` at the
  same `(k, c)` with `k = floor(0.8 * n)`. RIQITE uses the all-units
  convention. Before `762c4d08` this test gave the expected result. Post-, the call has
  `k = 40 > sum(Z) = 25`, the LP is infeasible, and the function
  silently returns `p.value = 0` -- the cross-validation no longer
  cross-validates.
- The same all-units `k = floor(0.8 * N)` (or `floor(0.9 * n)`)
  pattern appears in **ten** existing test sites:
  - `tests/testthat/test-CMRSS_SRE.R:171, 216, 344, 386, 442`
  - `tests/testthat/test-pval_scre.R:42, 90`
  - `tests/testthat/test-pval-cre.R:49`
  - `tests/testthat/test-solvers.R:95, 233`

That is not a documentation problem. It is the function's behavior
having shifted from `H_{k,c}` (all units) to `H_{k,c}^treat`
(treated only). The Slack follow-up to David asks him to choose
between:

(a) **Intentional shift to treated-only.** The function now tests
    `H_{k,c}^treat`. Then we need to update the docstring, examples,
    the ten test sites, and audit anything downstream -- in
    particular `com_block_conf_quant_larger`'s `set = "all"` path and
    the paper's experiment scripts in
    `/Users/jwbowers/repos/combined_stephenson_tests/code/` -- for
    assumptions about all-units `k`. (Per the original 2026-04-26
    audit, the paper's experiment scripts call only the wrapper
    `com_block_conf_quant_larger` and `com_conf_quant_larger_cre`,
    not `pval_comb_block` directly, so paper-side audit may be
    quick.)

(b) **`762c4d08` is a regression.** Line 1034 should revert to
    `p <- N - k`. The test suite goes back to green and there is no
    downstream audit.

**Both options are consistent with David's "the docs are wrong" reply
in some reading**, which is why the follow-up is needed before more
code moves.

## What was done in this session that survives

All committed and pushed to `bowers-illinois-edu/CMRSS`:

1. **renv setup** (commit `a3d09fa`). R 4.6.0 project library,
   `renv.lock`, `.Rprofile`, `renv/activate.R`, `renv/settings.json`,
   `renv/.gitignore`. `.Rbuildignore` updated to exclude renv from
   package build. ~305 packages installed; `gurobi` excluded
   (commercial, not on CRAN). `renv::status()` reports clean.

2. **Input validation in `pval_comb_block`** (commit `53001b0`).
   Added near `R/CMRSS_SRE.R:1036` (just below the `p <- m - k`
   line):
   ```r
   if (!is.numeric(k) || length(k) != 1L || k < 1 || k > m) {
     stop(sprintf(
       "k = %s is outside the feasible range 1..sum(Z) = %d for the current LP coverage constraint p = m - k at R/CMRSS_SRE.R:1034.",
       format(k), m
     ))
   }
   ```
   The error message is deliberately neutral about the hypothesis --
   it states the constraint without claiming `H_{k,c}` or
   `H_{k,c}^treat`. Correct under either resolution of the David
   question. Bumps `DESCRIPTION` to 0.2.6 and adds a `NEWS.md` entry.

3. **Test rewrite at
   `tests/testthat/test-pval-comb-block-p-convention.R`** (commit
   `53001b0`). Replaces the original three skipped all-units tests
   with three executable treated-only invariants:
   (i) no silent `p.value = 0 + test.stat = Inf` on out-of-range k
   (passes once the input validation guard is in place);
   (ii) valid k in `1..m_total` yields finite stat and p in `[0, 1]`;
   (iii) boundary `k = m_total` (so `p = 0`) is feasible.
   All three pass under the current code with the input-validation
   guard. They are neutral between (a) and (b).

4. **HANDOFF.md and PLAN.md** updated to record David's first reply
   and (in this rewrite) the follow-on finding.

Test edits I had **deliberately reverted** before committing:
`tests/testthat/test-CMRSS_SRE.R:344-345, 386-388, 442-444` (changing
`floor(0.8 * N)` to `floor(0.8 * m_total)`). These were assuming
interpretation (a). Reverting makes the failure pattern uniform
across all ten sites, which is easier for David to reproduce.

## How David should reproduce

The Slack message tells him:

```bash
git clone git@github.com:bowers-illinois-edu/CMRSS.git CMRSS_jake_audit
cd CMRSS_jake_audit
Rscript -e "renv::restore()"
Rscript -e "devtools::load_all('.', quiet = TRUE); testthat::test_dir('tests/testthat')"
```

He will see ten errors, all of the same shape:

```
Error in pval_comb_block(...):
k = 40 is outside the feasible range 1..sum(Z) = 25 for the current LP
coverage constraint p = m - k at R/CMRSS_SRE.R:1034.
```

The new test file `test-pval-comb-block-p-convention.R` passes 9/9 --
neutral signal, just confirms the guard works.

## Restarting after David replies

Likely scenario (a) -- intentional treated-only shift. Steps:

1. Update `pval_comb_block` docstring and example to use treated-only
   `k` (k in `1..sum(Z)`, example `k = floor(0.9 * sum(Z))` or
   similar). Match wording to David's preferred framing (`H_{k,c}^treat`).
2. Update the ten test sites listed above. Most just need
   `floor(0.8 * N)` -> `floor(0.8 * sum(Z))` or
   `floor(0.9 * n)` -> `floor(0.9 * sum(Z))`.
3. **Audit `com_block_conf_quant_larger`'s `set = "all"` path.**
   The wrapper at `R/CMRSS_SRE.R:~1422` swaps `Z <- 1 - Z` for the
   "control" and "all" branches, then calls into the same machinery.
   After the swap, `m` and `n - m` switch roles. Whether the wrapper
   correctly translates the user's intended (all-units) `k` into a
   treated-only `k` for the post-swap call needs to be checked
   carefully -- this is the most likely place for a subtle bug to
   hide.
4. **Decide what to do about `com_block_conf_quant_larger_trt`** at
   `R/CMRSS_SRE.R:1171, 1234`. Both lines still have `p <- n - k`
   (all-units). David did not touch them in `762c4d08`. If
   `pval_comb_block` is treated-only and the inversion sibling is
   all-units, they are testing different hypotheses despite the
   `_trt` suffix. Likely needs reconciliation.
5. **Audit paper experiment scripts in
   `/Users/jwbowers/repos/combined_stephenson_tests/code/`** for any
   call to `com_block_conf_quant_larger` that might depend on the
   pre-2025-12-18 behavior. The paper's reference code at
   `code/codes_20251026.R:1426` still has `p = N - k`. Re-running
   would probably be needed if the wrapper's behavior changed.
6. Update `tests/testthat/test-pval-comb-block-p-convention.R`'s
   header to remove "the inversion sibling uses `p <- n - k`" line
   if step 4 changes it.
7. `devtools::document()`, `devtools::check()`, and run the full
   test suite; expect 0 failures.

If scenario (b) -- regression -- steps:

1. Revert `R/CMRSS_SRE.R:1034` to `p <- N - k`. Keep the input
   validation guard but update its error message and feasibility
   range to `k <= n` (matching `n - k >= 0`).
2. The ten test sites and the new
   `test-pval-comb-block-p-convention.R` all pass without further
   edit. Update `test-pval-comb-block-p-convention.R` header to
   match.
3. `devtools::document()`, `devtools::check()`.

If David replies with something Jake hasn't anticipated: stop and
check with Jake, do not improvise.

## Other items still in PLAN.md (not touched this session)

Priority 1:
- **1B**. Verify column range `0:nb[i]` in `comb_matrix_block_stratum`
  (`R/CMRSS_SRE.R:704`) against paper's `eq:comb_per_stratum`. Possibly
  an over-enumeration. Independent of 1A; can move on this if 1A is
  blocked.

Priority 2:
- **2A**. Tie handling. `ties.method = "first"` in `rank()` calls at
  `R/CMRSS_CRE.R:13, 278` and `R/CMRSS_SRE.R:231, 799`. Paper may
  want `"random"` for finite-sample validity with discrete outcomes
  (`electric_teachers` has many ties). Fully independent of 1A.
- **2B**. Default `comb.method = 1` should flip to `2` per paper's
  Theorem 5. Depends on 1A being settled (the `p`/`k` semantics need
  to be fixed first).
- **2C**. `method_berger_boos` (`R/comparison_methods.R:539`) is
  mislabeled; it does a Bonferroni `pmax`, not Berger-Boos. Rename.

Priority 3:
- **3A**, **3B**, **3C**, **3D**, **3E**, **3F**. Cosmetic / docstring
  fixes. See `PLAN.md` for detail.

## Important context to preserve

- **Jake's role**: paper's first author and an applied statistician at
  UIUC. Treat the paper at
  `/Users/jwbowers/repos/combined_stephenson_tests/main.tex` as the
  authoritative description of intended behavior. Hypotheses
  `H_{k,c}` (eq:H_kc, ~line 511) and `H_{k,c}^treat` (Section 1.2)
  are both legitimate; which one this function tests is the open
  question.
- **David Kim's role**: co-author, current `cre` of the package, and
  active contributor. Do not assume his commits are wrong without
  evidence. Ask before reverting his work.
- **Paper's experiment scripts** in
  `/Users/jwbowers/repos/combined_stephenson_tests/code/` (excluding
  the embedded `codes_20251026.R` and `old_codes/`) produced the
  published numbers. They call `com_block_conf_quant_larger` (the
  wrapper) and `com_conf_quant_larger_cre`, not `pval_comb_block`
  directly. Per the original audit, paper-side numbers are likely
  unaffected by `762c4d08`, but if scenario (a) wins, the wrapper's
  `set = "all"` translation needs verification before claiming that.
- **Solvers**: HiGHS (open-source) is the default and what
  `R CMD check` will use unless Gurobi is installed locally. Tests
  use `skip_if_not(solver_available(...))`. Gurobi is in `Suggests`
  but is not in the renv lockfile.
- **renv**: project library is at
  `~/Library/Caches/org.R-project.R/R/renv/library/CMRSS_jake-2747cf55/...`
  (renv default cache layout). To restore on a fresh machine:
  `Rscript -e "renv::restore()"`. R 4.6.0 is the locked version.
- **ASCII only**: no unicode em dashes, en dashes, arrows, fancy
  quotes, ellipses, decorative bullets. Use `---`, `--`, `->`,
  straight quotes, `...`. Jake's global rule.
- **Workflow rules** at
  `/Users/jwbowers/repos/ai_workflow/CLAUDE_CODING.md`: tests-first;
  pause for review at three checkpoints (after tests, after
  implementation, at any unresolved design decision); WHY comments
  only; bump `DESCRIPTION` patch when an exported symbol or
  user-visible default changes. Project memory at
  `/Users/jwbowers/.claude/projects/-Users-jwbowers-repos-CMRSS-jake/memory/feedback_coding_workflow.md`
  points to the same file.
- **Bowers-illinois-edu org**: Jake's affiliation. The org repo is
  the working fork; David's repo is canonical.

## Files outside the repo to remember

- `/tmp/slack_to_david_followup.md` -- the active Slack draft to
  send. Edited by Jake; do not regenerate without checking with him.
- `/tmp/message_to_david.md`, `/tmp/slack_to_david.md` -- earlier
  drafts from 2026-04-26 (pre-David-reply). Probably stale; check
  before using.
- `/Users/jwbowers/repos/combined_stephenson_tests/` -- the paper
  repo. Main entry: `main.tex`. Reference R code:
  `code/codes_20251026.R`. Experiment scripts: rest of `code/`.

## Suggested next session opening (rewritten 2026-05-19; supersedes the older one)

1. Read the **TL;DR at the top of this file**. Skim the 2026-05-19
   update. The older sections (2026-04-28 "Current state", "The open
   question for David", "Restarting after David replies", etc.) are
   historical only -- do not act on them.
2. Confirm the working tree is clean and `main` is at the latest
   pushed commit (`git status`, `git log --oneline -3`).
3. Re-read workflow memory at
   `/Users/jwbowers/.claude/projects/-Users-jwbowers-repos-CMRSS-jake/memory/feedback_coding_workflow.md`
   before any code work. Re-read the terminology memory at
   `feedback_terminology_function_documentation.md` (write "function
   documentation," not "docstring").
4. Ask Jake which open item to tackle. The menu below was ordered by
   risk against an under-review manuscript. The paper is now at R&R,
   so the ordering still holds but the gate has changed: before
   starting anything under "Possible numerical change," ask whether
   he has reproduced and recorded the submitted numbers yet.
   - **Safe (no numerical change):**
     - **2C** -- rename `method_berger_boos` to e.g.
       `method_bonferroni_two_sided` (the function does Bonferroni
       `pmax`, not Berger-Boos; `R/comparison_methods.R:539-563`).
       Pure rename + deprecation shim.
     - **Coverage simulation for the wrapper** -- verify the
       (1 - alpha) joint coverage claim on synthetic data with
       known truth. No code change, just a long test.
     - **3A, 3B, 3E** -- pure function-documentation clarifications
       (PLAN.md).
     - **Scenario-(a) step 4** -- optional refactor of
       `com_block_conf_quant_larger_trt` from all-units to
       treated-only `k`. Functionally equivalent; mechanically
       removes the asymmetry with `pval_comb_block`.
   - **Possible numerical change (gate: submitted numbers reproduced
     and recorded first):**
     - **1B** -- column range `0:nb[i]` in
       `comb_matrix_block_stratum` (`R/CMRSS_SRE.R:704`) vs paper
       `eq:comb_per_stratum`. Possible over-enumeration. If wrong,
       `comb.method = 2` outputs shift.
     - **2A** -- `ties.method = "first"` vs `"random"` (`R/CMRSS_CRE.R:13, 278`;
       `R/CMRSS_SRE.R:231, 799`). Finite-sample validity question;
       `electric_teachers` has many ties.
     - **2B** -- default `comb.method = 1` -> `2` (now unblocked by
       item 1A). User-visible default change.
     - **3C, 3D** -- alpha-semantics docs and default harmonization
       that touch user-facing behavior.
   - **Scenario-(a) step 5** (paper-script audit at
     `combined_stephenson_tests/code/`) -- done 2026-09-07. Verified
     that all four run scripts call `com_block_conf_quant_larger` or
     `com_conf_quant_larger_cre` and never `pval_comb_block`, so the
     `k` guard is unreachable from the paper's code path. See the
     2026-09-07 section at the top of this file.
5. Do not start coding before Jake picks an item and confirms scope.
   For any item that might change numerical outputs, ask first whether
   the submitted numbers have been reproduced and recorded.
