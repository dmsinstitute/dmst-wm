#!/bin/bash
# run43.sh tag N r P eq lg seed  [env passes through: RHO BETA DMAX VMC VSW INIT THETA]
cd "$(dirname "$0")"
S=/tmp/claude-1000/-home-david--t3-scratch-2026-11-12-continue-from-the-physics-rcd-025befc9/5aac40c4-279b-49d9-87da-153f01702c8b/scratchpad/sim4
./sum43 $2 $3 1 $4 $5 $6 $7 $S/$1 2>>$S/log.txt
