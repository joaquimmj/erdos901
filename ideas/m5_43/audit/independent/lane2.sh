cd SCRATCH/review42/independent
while pgrep -f run2.sh >/dev/null; do sleep 2; done
zsh run3.sh > val3.txt 2>&1
for f in 48c409d233 6c29aebc23 c345fca93d 966f98be88; do echo "cov_$f start $(date +%T)"; nice ./pos 1 1 0 1 < cov_$f.txt; echo "rc $? $(date +%T)"; done > covres2.txt 2>&1
