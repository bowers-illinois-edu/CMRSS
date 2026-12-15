# Scripts behind fastRI_evaluation_2026-12-15.md

Each patch applies to the R/ folder of commit d9299ff with `patch -p1`.

- `r3.patch`: the three R changes, for Stephenson and polynomial scores.
- `r5b.patch`: the same three changes plus the search written in R.
- `cpp.patch`: the same three changes plus the two C++ functions of the
  proposal, copied here from ~/repos/fastperm/dev/cmrss-benchmark/.

To repeat the timings, choose a folder and set CMRSS_EVAL_DIR to it. Install
unpatched CMRSS into its subfolder `lib_base` and each patched copy into
`lib_r3`, `lib_r5b` and `lib_cpp`. Make a subfolder `bench`. For `cpp`, run
`R CMD SHLIB` on each .cpp file in `bench`. RIQITE 1.0.2 must be installed.

- `Rscript --vanilla run.R base stephenson 601 10000` times one analysis.
  Replace `base`, `stephenson` and 601 with another version, score or seed.
- `Rscript --vanilla chk.R` compares the search in R with the current one.
- `Rscript --vanilla ponly.R base` times one combined p-value.
