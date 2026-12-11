#!/bin/bash
# one run: scan.sh N r rho beta P eq lg seed [dmax]
cd "$(dirname "$0")"
S=/tmp/claude-1000/-home-david--t3-scratch-2026-11-12-continue-from-the-physics-rcd-025befc9/5aac40c4-279b-49d9-87da-153f01702c8b/scratchpad/sim2
tag=N$1_r$2_rho$3_b$4; [ -n "$9" ] && tag=${tag}_D$9 && export DMAX=$9
RHO=$3 BETA=$4 ./sum42 $1 $2 1 $5 $6 $7 $8 $S/$tag 2>>$S/log.txt
