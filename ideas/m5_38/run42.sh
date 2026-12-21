#!/bin/bash
# run42.sh v K : full floating-point chain for one order (l13 squares and paths, l15 covers h<=2, l18 covers h=3 checked by posall)
v=$1; K=$2; cd "$(dirname "$0")"; mkdir -p g4; export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 PYTHONUNBUFFERED=1
for f in gen4 cover covgen loc panel blocks3 seg cube posall; do g++ -O3 -march=native -std=c++17 -pthread -o $f $f.cpp || exit 1; done
g++ -O3 -march=native -std=c++17 -pthread -shared -fPIC -o libpolyev.so polyev.cpp || exit 1
echo "built"; timeout 6000 python3 -W ignore l13.py $v $K ${S1:-3000} 1; [ -f g4/cd_${v}_$K.pkl ] && exit 0
[ -f g4/pd_${v}_$K.pkl ] || { echo "no state after l13"; exit 1; }
timeout 5000 python3 -W ignore l15.py $v $K ${S2:-3000} "1,0 2,0"; [ -f g4/cf_${v}_$K.pkl ] && exit 0
TARGET=1e-7 timeout 10500 python3 -W ignore l18.py $v $K ${S3:-9000}
