cd SCRATCH/review42/independent
for f in 24_42_1251 24_42_1501 24_42_1051 24_42_901 ; do nice ../../venv/bin/python -W ignore ev2.py certs/c_$f.json; done
