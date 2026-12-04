#!/bin/bash
# usage: run.sh jobs.txt out.log   (one job per line: file line flat sub seed; flat "_" = none)
cd "$(dirname "$0")"
while read f l fl sub seed; do
  [ "$fl" = "_" ] && fl=""
  echo "== $f $l flat=$fl sub=$sub seed=$seed" >> $2
  timeout ${TO:-200} python3 symflat.py --file $f --line $l --flat "$fl" --sub $sub --seed $seed --time ${TL:-120} 2>&1 | cut -c1-3000 >> $2
done < $1
