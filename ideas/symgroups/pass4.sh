#!/bin/bash
# pass 4: longer budget (T=180 s) on the groups the angle asked for that pass 3 could not decide in 15-25 s.
# Results go to out_n5_long/ and out_n6_long/ (run_all.sh skips anything already in its OUT dir).
cd "$(dirname $0)/../.."
D=ideas/symgroups; G=$D/groups; export OMP_NUM_THREADS=1
run() {  # N REC tag v args
  timeout 300 python3 search/cegar.py --n $1 --v $4 $5 --record $2 --time 180 --iter-time 120 --out $D/out_n$1_long > $D/out_n$1_long_$3_v$4.log 2>&1
  echo "n=$1 $3 v=$4: $(tail -1 $D/out_n$1_long_$3_v$4.log | cut -c1-220)"
}
run 5 51 cyclic 19 "--group cyclic"
run 5 51 cyclic 20 "--group cyclic"
run 6 147 s3z7_x_7 21 "--group-file $G/s3z7_x_7.json"
run 6 147 z3f21_x_7 21 "--group-file $G/z3f21_x_7.json"
run 6 147 s3f21_x_7 21 "--group-file $G/s3f21_x_7.json"
run 6 147 cyclic 16 "--group cyclic"
run 5 51 z5x3_f0 15 "--group-file $G/z5x3_f0.json"
run 6 147 dih_16 16 "--group-file $G/dih_16.json"
