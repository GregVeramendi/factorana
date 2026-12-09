#!/bin/bash
# T13: nlminb without any Hessian against the plain nlminb fits of T11, one fit at a time.
# Usage: ./run_t13.sh <lib_dir with a -O2 build that has use_hessian> [cores] [cases]
cd "$(dirname "$0")"; LIB="$1"; CORES="${2:-8}"
if [ $# -ge 2 ]; then shift 2; else shift $#; fi
CASES="${*:-s3a_20000 s3_5000 s1_20000 s5t3_2000}"
{
echo "== T13 start $(date), $CORES cores, cases: $CASES"
for c in $CASES; do Rscript t13_no_hessian.R $c "$LIB" $CORES 2>&1 | grep -E "^T13|Error|error"; done
Rscript t13_no_hessian.R summary
echo "== T13 end $(date)"
} >> results/t13_run.log 2>&1
touch results/t13.done
