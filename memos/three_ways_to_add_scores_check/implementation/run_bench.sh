#!/bin/sh
# Run each case of bench.R in its own R process under /usr/bin/time -l and
# keep the elapsed time and the peak memory ("maximum resident set size").
# R runs from the package's folder, where .Rprofile starts renv and its
# library holds RIQITE.
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here/../../.."
out="$here/bench_output.txt"
: > $out
for args in "pval 10801.06" "pval 23238.89" "pval 50000" "comb" "ci"; do
  echo "== $args" >> $out
  /usr/bin/time -l Rscript "$here/bench.R" $args 2> "$here/time.tmp" | grep -v -e renv -e "left-over" -e "Consider removing" >> $out
  grep -e "Error" -e "real" -e "maximum resident set size" "$here/time.tmp" >> $out
done
rm -f "$here/time.tmp"
echo finished >> $out
