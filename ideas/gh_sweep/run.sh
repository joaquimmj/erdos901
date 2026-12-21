#!/bin/bash
# usage: run.sh v w minutes
set -e
pip install -q highspy
cd "$(dirname "$0")"
g++ -O3 -march=native -o xgen xgen.cpp
OMP_NUM_THREADS=4 python3 -u sweep.py "$@"
