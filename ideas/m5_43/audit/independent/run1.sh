cd SCRATCH/review42/independent
for f in 23_42_951 23_42_1301 24_42_0 23_42_0 26_42 23_42_1101 22_42 20_42 18_42 21_42 17_42 27_42 29_42 28_42 19_42 25_42; do nice ../../venv/bin/python -W ignore ev.py certs/c_$f.json; done
