#!/usr/bin/env python3
"""Rows of cgen.cpp against their definition: average over all relabellings of the non-root vertices, on random small hypergraphs."""
import subprocess, random, itertools, tempfile, os, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); import sys; sys.path.insert(0,H+"/../triples_lp"); from rlp import can
def test(n,v,K,seed,m=120):
    g=random.Random(seed); E=g.sample(list(itertools.combinations(range(v),n)),K); x=v-1; D=sum(x in e for e in E); W=v-1
    if D==0: return test(n,v,K,seed+100,m)
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([H+"/cgen",str(n),str(v),"0",str(K),str(D),"1","5","3",d+"/r"],check=True,stderr=subprocess.DEVNULL); f=open(d+"/r.tag").read().split("\n"); N=int(f[0]); ty=[tuple(map(int,l.split())) for l in f[1:N+1]]; tags=[l for l in f[N+1:] if l]; R=np.fromfile(d+"/r.bin").reshape(-1,N+1)
    id={t:i for i,t in enumerate(ty)}; T=np.zeros(N); cl=np.zeros(N)
    S=[(frozenset(e)-{x},int(x in e)) for e in E]; seen={}
    for a,ma in S:
        for b,mb in S:
            for c,mc in S: k=len(a&b&c); t=(4*ma+2*mb+mc,k,len(a&b)-k,len(a&c)-k,len(b&c)-k); T[id[can(t)]]+=1; seen.setdefault(id[can(t)],set()).add(t)
    for i,s in seen.items():
        t=next(iter(s)); orb=set(); m1=(t[0]>>2&1,t[0]>>1&1,t[0]&1); p=((0,t[2],t[3]),(t[2],0,t[4]),(t[3],t[4],0))
        for q in itertools.permutations(range(3)): orb.add((m1[q[0]]*4+m1[q[1]]*2+m1[q[2]],t[1],p[q[0]][q[1]],p[q[0]][q[2]],p[q[1]][q[2]]))
        T[i]/=len(orb)
    err=0; perms=list(itertools.permutations(range(W))); ix=g.sample(range(len(R)),min(m,len(R)))
    for j in ix:
        w=tags[j].split(" "); sz=[int(z) for z in w[0].split(":")[1:]]; cell=[c for c,s in enumerate(sz) for _ in range(s)]; tot=0
        F=[(float(q.split(";")[0]),[tuple(float(z) if h==0 else int(z) for h,z in enumerate(t.split(","))) for t in q.split(";")[1:]]) for q in w[1:]]
        for p in perms:
            pr=1
            for c,ts in F:
                val=c
                for s,X,mm in ts: val+=s*sum(1 for a,ma in S if mm>>ma&1 and all(X>>cell[p[u]]&1 for u in a))
                pr*=val
                if not pr: break
            tot+=pr
        err=max(err,abs(tot/len(perms)-(R[j,0]+R[j,1:]@T)))
    print("n",n,"v",v,"K",K,"D",D,"rows",len(R),"tested",len(ix),"max error %.1e"%err,flush=True); assert err<1e-8
for a in ((3,6,7,1),(3,6,9,2),(3,7,8,3,25),(4,7,8,4,25)): test(*a)
