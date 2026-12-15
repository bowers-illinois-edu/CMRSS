#!/bin/bash
# Run one of the paper's scripts in a scratch copy of the project with a
# chosen library. $1 is A (the paper's library) or B (new CMRSS and RIQITE
# in front of it). $2 is the script.
export CORES=6 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [ "$1" = "A" ]; then export R_LIBS=/Users/jwbowers/repos/combined_stephenson_tests/renv/library/macos/R-4.6/aarch64-apple-darwin23; else export R_LIBS=/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/90353907-3ab9-4404-a257-3262d6b38c6a/scratchpad/libB:/Users/jwbowers/repos/combined_stephenson_tests/renv/library/macos/R-4.6/aarch64-apple-darwin23; fi
cd /private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/90353907-3ab9-4404-a257-3262d6b38c6a/scratchpad/proj$1
Rscript --vanilla -e 'for (p in c("CMRSS", "RIQITE")) { d <- packageDescription(p); cat(p, d$Version, if (is.null(d$RemoteSha)) "local" else d$RemoteSha, "\n") }; source(commandArgs(TRUE)[1])' code/$2 > /private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/90353907-3ab9-4404-a257-3262d6b38c6a/scratchpad/proj$1/$2.log 2>&1
