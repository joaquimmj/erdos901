#!/bin/bash
# n a k f : Seymour-type port gadgets with v = a*k+f >= 2n-1, v <= 15, heavy = m(n-a)
cd "$(dirname "$0")"
for spec in "6 3 4 0" "6 4 3 0" "6 5 2 1" "6 3 3 2" "6 2 5 1" "6 3 4 1" "6 4 3 1" "6 5 2 2" "6 3 5 0" \
            "7 3 5 0" "7 4 4 0" "7 5 3 0" "7 6 2 1" "7 2 7 0" "7 3 4 1" "7 4 3 1" "7 5 2 3" \
            "8 3 5 0" "8 5 3 0" "8 6 2 3" "8 7 2 1"; do
  set -- $spec
  echo "== n=$1 a=$2 k=$3 f=$4"
  timeout 600 nice python3 portgadget.py --n $1 --a $2 --k $3 --f $4 --time 150 2>&1
done
