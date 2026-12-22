#!/bin/bash
# run43.sh v K a b [iv] : l20.py on the case a <= L <= b (brsolve.py), three-free-vertex covers on the pair-counting domain (dom.py); iv=1 adds weighted pair-counting rows (jdom.py)
v=$1; K=$2; cd "$(dirname "$0")"; mkdir -p g4; export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 PYTHONUNBUFFERED=1 NT=4 SPECONLY=1 H3=1 H3S=0 H3T=10 DOM=1 TARGET=${TARGET:-2e-6} BR=$3,$4 IV=${5:-0}
for f in gen4 cover covgen loc panel blocks3 seg cube posall4; do g++ -O3 -march=native -std=c++17 -pthread -w -o $f $f.cpp || exit 1; done
g++ -O3 -march=native -std=c++17 -pthread -shared -fPIC -o libpolyev.so polyev.cpp || exit 1
cp start/pool3_${v}_${K}.npy g4/ 2>/dev/null
timeout ${SECS:-20400} python3 -W ignore l20.py $v $K 18500 start/s_${v}_${K}.pkl g4/cl_${v}_${K}_$3.pkl
# exact certificate, then the independent checker on this file alone (exit code 3 = accepted, other orders missing)
P=g4/cl_${v}_${K}_$3.pkl
if [ -f $P ] && [ "$K" = 43 ]; then python3 -W ignore make/mk42.py $P g4/c_${v}_43_$3.json 2>&1 | tail -12; [ -f g4/c_${v}_43_$3.json ] && python3 -I check43.py --threads 4 g4/c_${v}_43_$3.json; fi; true
