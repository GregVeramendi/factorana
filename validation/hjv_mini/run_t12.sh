#!/bin/bash
# T12: a finite-difference Hessian from the analytical gradient against the analytical Hessian, on the T11 cases.
# Usage: ./run_t12.sh <lib_dir with a -O2 build of the package> [cores, default 6] [cases, default all four]
cd "$(dirname "$0")"; LIB="$1"; CORES="${2:-6}"; if [ $# -ge 2 ]; then shift 2; else shift $#; fi
CASES="${*:-s3a_20000 s3_5000 s1_20000 s5t3_2000}"
mkdir -p results/t12
{
echo "== T12 start $(date)"
for c in $CASES; do Rscript t12_fd_hessian.R $c "$LIB" $CORES 2>&1; done
Rscript t12_fd_hessian.R summary
echo "== T12 end $(date)"
} > results/t12_run.log 2>&1
touch results/t12.done
