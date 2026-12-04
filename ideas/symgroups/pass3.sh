#!/bin/bash
# pass 3 (resumed session): remaining jobs, short budgets, each list capped in wall time
cd "$(dirname $0)/../.."
D=ideas/symgroups
timeout 1800 bash $D/run_all.sh 5 51 25 $D/jobs_n5.txt > $D/pass3_n5.txt 2>&1
timeout 1800 bash $D/run_all.sh 6 147 15 $D/jobs_n6.txt > $D/pass3_n6.txt 2>&1
