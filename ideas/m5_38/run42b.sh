#!/bin/bash
# run42b.sh v start.pkl : (l20.py) 42 edges with covers of up to three free vertices, every polynomial checked on all configurations
v=$1; cd "$(dirname "$0")"; mkdir -p g4; export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 PYTHONUNBUFFERED=1 NT=4 H3=1 H3T=10 TARGET=4e-6
for f in gen4 cover covgen loc panel blocks3 seg cube posall posall2; do g++ -O3 -march=native -std=c++17 -pthread -o $f $f.cpp || exit 1; done
g++ -O3 -march=native -std=c++17 -pthread -shared -fPIC -o libpolyev.so polyev.cpp || exit 1
cp start/pool3_${v}_42.npy g4/ 2>/dev/null
timeout 20400 python3 -W ignore l20.py $v 42 18500 start/$2 g4/cl_${v}_42.pkl
