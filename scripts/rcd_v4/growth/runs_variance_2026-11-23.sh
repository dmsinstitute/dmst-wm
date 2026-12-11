#!/bin/bash
# spec 46: the variance-scaling run (sequential; numpy's BLAS uses all cores)
cd "$(dirname "$0")"
for n in 250 500 1000 2000; do for d in 2 3 4 5; do python3 variance_scaling.py $d $n 200 $((1000*d+n)); done; done
for d in 4 2 5 3; do python3 variance_scaling.py $d 4000 120 $((1000*d+4000)); done
for d in 4 2 5 3; do python3 variance_scaling.py $d 8000 60 $((1000*d+8000)); done
echo ALLDONE
