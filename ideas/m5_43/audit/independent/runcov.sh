cd SCRATCH/review42/independent
for f in 9f26c33463 5da20140a5 dc5d9963bd ae86fbfc4e 557d86bb5f 304bd61196 540e814433 8f995288c8 78d9ec36b4 ba8ce98d35 3ec64e8211 6c29aebc23 48c409d233; do echo "cov_$f start $(date +%T)"; nice ./pos 1 1 0 1 < cov_$f.txt; echo "rc $? $(date +%T)"; done
