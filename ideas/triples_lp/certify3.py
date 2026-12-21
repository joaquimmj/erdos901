#!/usr/bin/env python3
"""As certify.py, with the cubic rows of gen3.cpp (multipliers from lp3.py).  Usage: certify3.py n v K [w]
Writes certs/cert_n_v_K.json; the proof is check_cert.py."""
import sys, json, os
from fractions import Fraction as Fr
from lp3 import LP, H
n,v,K=map(int,sys.argv[1:4]); w=int(sys.argv[4]) if len(sys.argv)>4 else 1
z,mult,_=LP(n,v,w).dual(K); print(f"n={n} v={v} K={K}: margin {z:.3e}")
if z>-1e-8: sys.exit("no certificate")
c={}
for t,x in mult.items():
    x*={"E2":K,"L":K*K}.get(t.split(":")[0],1)      # normalisation of check_cert.py
    q=Fr(x).limit_denominator(10**16)
    if q: c[t]=str(q)
json.dump(dict(n=n,v=v,K=K,claim=f"m({n},{v}) > {K}",mult=c),open(f"{H}/certs/cert_{n}_{v}_{K}.json","w"),indent=0); print("written, rows used:",len(c))
