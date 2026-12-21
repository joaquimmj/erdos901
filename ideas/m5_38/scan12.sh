#!/bin/sh
# usage: printf 'v K\n' | ./scan11.sh SECS NPAR THREADS
S=$1; N=$2; export OPENBLAS_NUM_THREADS=$3; export S
xargs -P $N -L1 sh -c 'perl -e "alarm shift; exec @ARGV" $((S+200)) python3 -W ignore l12.py $0 $1 $S 1 > g4/wc_$0_$1.txt 2>&1; tail -n 1 g4/wc_$0_$1.txt >> g4/scan12.log'
