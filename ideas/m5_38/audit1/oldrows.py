# identity test of oldcert.py's rows: value on random hypergraphs == brute-force average over ALL placements (n=5, small v)
import json, random, subprocess, sys, itertools, re
from fractions import Fraction as Fr
from collections import Counter, defaultdict
import numpy as np
rng=random.Random(3); src=open("oldcert.py").read().split("O=defaultdict(Fr)")[0].replace('d=json.load(open(sys.argv[1]))','d=D')
def Tc(E):
    c=Counter()
    for t in itertools.product(E,repeat=3):
        m=[0]*8
        for x in range(v): m[sum((x in e)<<j for j,e in enumerate(t))]+=1
        c[tuple(m)]+=1
    return c
worst=0
for v,K in ((8,5),(9,6),(10,4),(10,7)):
    E=[frozenset(e) for e in rng.sample(list(itertools.combinations(range(v),5)),K)]; T=Tc(E); ms=[sum(1<<x for x in e) for e in E]
    S=np.arange(1<<v); f=sum(((S&m)==m).astype(int)+((S&m)==0) for m in ms); pc=lambda x: np.array([bin(y).count("1") for y in x.tolist()])
    tags=[]
    for _ in range(12):       # Q rows with random class sizes
        cl=[rng.randrange(4) for _ in range(v)]; e=rng.sample(range(v),5); q=[cl.count(k) for k in range(4)]; p=[sum(cl[x]==k for x in e) for k in range(4)]; tags.append("Q:"+",".join(map(str,p+q)))
    for _ in range(12):       # P rows
        a,b=rng.sample(E,2); Z=set(x for x in range(v) if rng.random()<.5); i=len(a&b); tags.append("P:%d,%d,%d,%d,%d"%(i,len(Z),len(Z&a&b),len(Z&(a-b)),len(Z&(b-a))))
    tags+=["E1","E2"]+["L:%d"%i for i in range(max(0,10-v),6)]
    for t in tags:
        g=dict(D=dict(n=5,v=v,K=K,mult={t:"1"}),__name__="x"); exec(src,g); val=float(g["const"]+sum(x*T.get(m,0) for m,x in g["tot"].items())); ref=0.
        name,_,arg=t.partition(":"); arg=tuple(map(int,arg.split(","))) if arg else ()
        if name=="P":
            i,s,a,b,c=arg
            for A in E:
                for B in E:
                    if len(A&B)!=i: continue
                    M=lambda X: sum(1<<x for x in X); ok=(pc(S)==s)&(pc(S&M(A&B))==a)&(pc(S&M(A-B))==b)&(pc(S&M(B-A))==c); ref+=(f[ok]-1).mean()
        elif name=="Q":
            p,q=arg[:4],arg[4:]; X=pc(S)
            for A in ms:
                num=cnt=0; XA=pc(S&A)
                for s1 in S[(X==q[2]+q[3])&(XA==p[2]+p[3])].tolist():
                    ok=(X==q[1]+q[3])&(XA==p[1]+p[3])&(pc(S&s1)==q[3])&(pc(S&s1&A)==p[3]) if v<=9 else None
                    if ok is None:
                        ok=(X==q[1]+q[3])&(XA==p[1]+p[3]); T2=S[ok]; T2=T2[(pc(T2&s1)==q[3])]; T2=T2[pc(T2&s1&A)==p[3]]; num+=(f[s1]-1)*(f[T2]-1).sum(); cnt+=len(T2)
                    else: num+=(f[s1]-1)*(f[ok]-1).sum(); cnt+=ok.sum()
                ref+=num/cnt
        worst=max(worst,abs(val-ref)); assert abs(val-ref)<1e-8,(v,K,t,val,ref)
    print("v",v,"K",K,len(tags),"rows of the old certificate format equal brute force, max error",worst,flush=True)
