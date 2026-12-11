#!/bin/bash
# chain.sh tag r   (env BETE etc. pass through): N=200 fit+run, then N=400 seeded with the N=200 guide
cd "$(dirname "$0")"
S=/tmp/claude-1000/-home-david--t3-scratch-2026-11-12-continue-from-the-physics-rcd-025befc9/5aac40c4-279b-49d9-87da-153f01702c8b/scratchpad/sim4
export WIN=10 VSW=5
VMC=50 ./sum43 200 $2 1 200 100 60 31 $S/$1_N200 2>>$S/log.txt
THETA=$S/$1_N200.theta VMC=25 ./sum43 400 $2 1 200 100 60 32 $S/$1_N400 2>>$S/log.txt
