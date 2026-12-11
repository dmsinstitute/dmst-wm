#!/bin/bash
# spec 42 runs: args = N ra P equil_sweeps log_sweeps seed (rb = 1)
cd "$(dirname "$0")"
S="/tmp/claude-1000/-home-david--t3-scratch-2026-11-12-continue-from-the-physics-rcd-025befc9/5aac40c4-279b-49d9-87da-153f01702c8b/scratchpad/sim"
run() { ./sum41 $1 $2 1 $3 $4 $5 $6 $S/N$1_r$2_P$3 2>>$S/log.txt; }
export -f run; export S
( for r in 1 10 100; do echo "1000 $r 100 400 40 21"; done; for r in 0.3 1 3 10 30 100; do echo "500 $r 100 400 60 11"; done; echo "500 1 300 400 60 12" ) | xargs -P 4 -L 1 bash -c 'run $0 $1 $2 $3 $4 $5'
echo ALLDONE >> $S/log.txt
