#!/bin/bash
# run42b.sh v start.pkl : 42 edges with covers of up to three free vertices, every polynomial checked on all configurations
v=$1; cd "$(dirname "$0")"; mkdir -p g4; export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 PYTHONUNBUFFERED=1 NT=4 H3=1 H3T=40 TARGET=5e-6
for f in gen4 cover covgen loc panel blocks3 seg cube posall; do g++ -O3 -march=native -std=c++17 -pthread -o $f $f.cpp || exit 1; done
g++ -O3 -march=native -std=c++17 -pthread -shared -fPIC -o libpolyev.so polyev.cpp || exit 1
timeout 20000 python3 -W ignore l19.py $v 42 18000 start/$2 g4/ck_${v}_42.pkl
