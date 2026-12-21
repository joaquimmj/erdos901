#!/bin/sh
# loop.sh v n : n short runs of kd.py (each about one minute), stops when a certificate exists
export OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 NT=2; cd ../k38
for i in $(seq $2); do [ -e g4/done_$1_${3:-38} ] && break; ../../venv/bin/python -W ignore kd.py $1 ${3:-38} 60 sep >> g4/k_$1_${3:-38}.txt 2>&1; done
