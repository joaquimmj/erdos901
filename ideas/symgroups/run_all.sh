#!/bin/bash
# Usage: ideas/symgroups/run_all.sh N RECORD TIME [JOBLIST]  (from the worktree root)
# Runs CEGAR on every group in ideas/symgroups/groups (and cyclic Z_v) for n=N, target RECORD-1.
N=$1; REC=$2; T=$3; D=ideas/symgroups; OUT=$D/out_n$N
mkdir -p $OUT
MINV=$([ $N = 5 ] && echo 14 || echo 13)   # m(5,13) >= 51: a 50-edge 5-graph needs >= 14 vertices
export OMP_NUM_THREADS=1
JOBS=${4:-$OUT/jobs.txt}; [ -n "$4" ] || python3 $D/order_jobs.py $D/groups $N $MINV > $JOBS
for f in $(cat $JOBS); do
  name=$(basename $f .json)
  if [ "${name:0:4}" = "cyc_" ]; then v=${name#cyc_}; args="--group cyclic"; tag=cyclic; else
    v=$(python3 -c "import json;print(json.load(open('$f'))['v'])"); args="--group-file $f"; tag=$name; fi
  [ -f $OUT/n${N}_v${v}_${tag}_s0.json ] && continue
  timeout $((T+120)) python3 search/cegar.py --n $N --v $v $args --record $REC --time $T --iter-time 60 --out $OUT > $OUT/${tag}_v$v.log 2>&1
  echo "$tag v=$v: $(tail -1 $OUT/${tag}_v$v.log | cut -c1-160)"
done
