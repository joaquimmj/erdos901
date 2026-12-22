cd SCRATCH/review42/independent
C=SCRATCH/m38lp/exact42
# lane 1 is finished when it reaches the v=21 rows that lane 2 already does
while ! grep -q cov_6c29aebc23 covres.txt; do sleep 2; done
R=$(pgrep -f "zsh runcov.sh"); Q=$(pgrep -P $R -x pos); kill $R; kill $Q
echo "lane1 stopped $(date +%T)"
for f in 18_42 17_42 27_42 29_42 28_42 19_42; do cmp $C/certs/c_$f.json certs/c_$f.json || echo "CHANGED $f"; date +%T; PYTHONDONTWRITEBYTECODE=1 nice ../../venv/bin/python -W ignore $C/check/check42.py --threads 2 $C/certs/c_$f.json | grep -v "^THEOREM"; done
while pgrep -f lane2.sh >/dev/null; do sleep 3; done
for f in 23_42_951 23_42_1301 23_42_0 23_42_1101 24_42_0 24_42_1251 24_42_1501 24_42_1051 24_42_901 22_42 26_42 20_42 25_42 21_42; do cmp $C/certs/c_$f.json certs/c_$f.json || echo "CHANGED $f"; date +%T; PYTHONDONTWRITEBYTECODE=1 nice ../../venv/bin/python -W ignore $C/check/check42.py --threads 2 $C/certs/c_$f.json | grep -v "^THEOREM"; done
