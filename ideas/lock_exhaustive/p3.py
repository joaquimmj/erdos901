"""tau of the residual for T of size t in random near-covering H.  p3.py v t seed mx"""
import sys,itertools,time
from randh import randh; from test_game import inst,run
v,t,seed,mx=map(int,sys.argv[1:5]); H,u=randh(v,37,seed); deg=[sum(p in e for e in H) for p in range(v)]; top=sorted(range(v),key=lambda p:-deg[p])
print("uncovered pairs",u,"degrees",sorted(deg))
for T in (top[:t],top[-t:]):
    a,m=inst(H,T,1,mx); a=a.replace(" 1 %d "%mx," 99 %d "%mx,1); 
    import re
    a=a.split("\n",1); h=a[0].split(); h[3]="1e6"; print("T degrees",[deg[p] for p in T],"residual edges",m,run(" ".join(h)+"\n"+a[1])[0],flush=True)
