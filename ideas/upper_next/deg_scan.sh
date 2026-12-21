#!/bin/sh
# Allowed root degrees d (floating rooted triple LP, ideas/triples_lp/rlp.py) for K edges on v vertices.
# Usage: deg_scan.sh v K dmax   -> one line per d: "v K d margin open|EXCLUDED"
R=$(dirname "$0")/../triples_lp
v=$1; K=$2; dmax=$3; d0=$(( (v - 1 + 3) / 4 ))
for d in $(seq $d0 $dmax); do OMP_NUM_THREADS=1 nice -n 10 timeout 60 python3 $R/rlp.py 5 $v $K $d --pairs || echo "5 $v $K $d timeout"; done
