#!/bin/bash
# pass 5: n=6 cyclic Z_v and dihedral D_v not reached by pass 3 (T=60 s each).
cd "$(dirname $0)/../.."
D=ideas/symgroups; G=$D/groups; export OMP_NUM_THREADS=1
run() {  # tag v args
  timeout 200 python3 search/cegar.py --n 6 --v $2 $3 --record 147 --time 60 --iter-time 60 --out $D/out_n6 > $D/out_n6/$1_v$2.log 2>&1
  echo "n=6 $1 v=$2: $(tail -1 $D/out_n6/$1_v$2.log | cut -c1-220)"
}
for v in 19 20 21; do run dih_$v $v "--group-file $G/dih_$v.json"; done
for v in 17 18 19 20 21; do run cyclic $v "--group cyclic"; done
