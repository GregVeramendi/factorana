#!/bin/bash
# T11: quasi-Newton start against plain nlminb on the mini model, 8 cores, one fit at a time.
# Usage: ./run_t11.sh <lib_dir with a -O2 build of the package>
cd "$(dirname "$0")"; LIB="$1"
{
echo "== T11 start $(date)"
for c in s3a_20000 s3_5000 s1_20000 s5t3_2000; do
  for m in newton qn; do Rscript t11_qn_timing.R $c $m "$LIB" 8 2>&1 | grep -E "^T11|Error|error"; done
done
Rscript t11_qn_timing.R summary
echo "== T11 end $(date)"
} > results/t11_run.log 2>&1
touch results/t11.done
