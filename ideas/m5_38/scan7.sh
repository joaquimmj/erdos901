#!/bin/sh
# lines "v K" ; $1 = seconds per case, $2 = parallel cases
export OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 S=$1
xargs -P $2 -L1 sh -c 'python3 -W ignore l7.py $0 $1 $S > g4/w7_$0_$1.txt 2>&1; tail -n 1 g4/w7_$0_$1.txt | cut -c1-200 >> g4/scan7.log'
