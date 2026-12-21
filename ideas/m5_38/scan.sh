#!/bin/sh
# scan.sh "v K" lines on stdin
export OPENBLAS_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3
xargs -P 3 -L1 sh -c 'python3 -W ignore l4e.py $0 $1 100 > g4/z_$0_$1.txt 2>&1; tail -n 1 g4/z_$0_$1.txt >> g4/scan.log'
