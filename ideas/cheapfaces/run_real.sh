#!/bin/bash
# realistic face-type sweep, n = 6..10 (one core, <= 800 s per n)
cd "$(dirname "$0")"
for n in ${NS:-6 7 8 9 10}; do
  timeout ${TL:-800} python3 fsweep.py --n $n --sweep ${P:-8} --types ${TYPES:-types_real.json} --table none --time 10 > logs/${TAG:-real}_n$n.log 2>&1
done
