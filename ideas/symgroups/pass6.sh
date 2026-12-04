#!/bin/bash
# pass 6: two small n=5 groups left undecided at 60 s, retried with T=300 s.
cd "$(dirname $0)/../.."
D=ideas/symgroups; G=$D/groups; export OMP_NUM_THREADS=1
for j in z6x2_f2:14 z7x2_f1:15; do
  t=${j%:*}; v=${j#*:}
  timeout 420 python3 search/cegar.py --n 5 --v $v --group-file $G/$t.json --record 51 --time 300 --iter-time 300 --out $D/out_n5_long > $D/out_n5_long_${t}_v$v.log 2>&1
  echo "n=5 $t v=$v: $(tail -1 $D/out_n5_long_${t}_v$v.log | cut -c1-220)"
done
