#!/bin/sh
export OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
xargs -P 4 -L1 sh -c 'python3 -W ignore mkcert.py $0 $1 200 > g4/k_$0_$1.txt 2>&1'
