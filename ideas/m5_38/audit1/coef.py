# Exact closed-form coefficients (own enumeration of ordered types, own formulas) of sampled base rows, compared with gen4's .bin at the real v.
import sys, random, itertools, numpy as np
from fractions import Fraction as Fr
from math import comb
from collections import defaultdict, Counter
v,K,fn,cap=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]); rng=random.Random(int(sys.argv[5])); dmin=-(-(v-1)//4); n=5
def types(r):   # all ordered r-types on v vertices, own enumeration: add one edge at a time to the Venn vector
    L=[(v,)]
    for j in range(r):
        N=[]
        for m in L:
            for z in itertools.product(*[range(min(n,x)+1) for x in m]):
                if sum(z)==n: N.append(tuple(a-b for a,b in zip(m,z))+z)
        L=N
    return L
OT={r:types(r) for r in range(1,5)}
PM=[[sum(((k>>j)&1)<<p[j] for j in range(4)) for k in range(16)] for p in itertools.permutations(range(4))]; memo={}
def orb(m):
    if m not in memo:
        L=[]
        for P in PM:
            u=[0]*16
            for k in range(16): u[P[k]]=m[k]
            L.append(tuple(u))
        q=min(L)
        for u in L: memo[u]=q
    return memo[m]
def up(m,r):    # r-type -> 4-type with the last edge repeated
    u=[0]*16
    for k,x in enumerate(m): u[k|(sum(1<<j for j in range(r,4)) if k>>(r-1)&1 else 0)]=x
    return tuple(u)
orbits=set(map(orb,OT[4])); print("v",v,"ordered 4-types",len(OT[4]),"orbits",len(orbits),"3-types",len(OT[3]),flush=True)
ty=[tuple(map(int,l.split())) for l in open(fn+".ty")]; assert len(ty)==len(orbits) and set(map(orb,ty))==orbits
ix={orb(t):i for i,t in enumerate(ty)}
ONE=orb((v-5,)+(0,)*14+(5,))
def mono(m,nf,u,c):         # E of prod over the u extra edges of ([e in S]+[e in V\S]), |S & region s| = c_s
    M=1<<nf; tot=Fr(0); den=1
    for s in range(M): den*=comb(sum(m[s|h<<nf] for h in range(1<<u)),c[s])
    for side in range(1<<u):
        w=1
        for s in range(M):
            free=m[s]; inn=0
            for h in range(1,1<<u):
                z=m[s|h<<nf]
                if z:
                    if h&side==h: inn+=z
                    elif h&side: w=0
            w*=comb(free,c[s]-inn) if c[s]>=inn else 0
            if not w: break
        tot+=w
    return tot/den
def coefs(name,arg):
    r=defaultdict(Fr)
    if name=="F": nf=0; fix=(v,); s,k,l=arg; roots=[k,k+1,l,l+1]
    else:
        fix,b=arg; nf={2:1,4:2,8:3}[len(fix)]
        roots={"P":lambda k:[1],"I":lambda k:[k,k+1],"T":lambda k:[1,k,k+1],"D":lambda k:[dmin],"DD":lambda k:[k,k+1],"C":lambda k:[1],"CC":lambda k:[k,k+1]}[name.rstrip("0123456789")](int("0"+name.strip("PITDCF")))
    pol=[1]                          # prod (x-root), ascending
    for q in roots: pol=[(pol[i-1] if i else 0)-q*(pol[i] if i<len(pol) else 0) for i in range(len(pol)+1)]
    M=1<<nf
    for u,a in enumerate(pol):
        if not a: continue
        if nf+u==0: r[ONE]+=Fr(a,K); continue
        for m in OT[nf+u]:
            if any(sum(m[s|h<<nf] for h in range(1<<u))!=fix[s] for s in range(M)): continue
            if name=="F": x=mono(m,0,u,(arg[0],))
            elif name[0] in "PIT": x=mono(m,nf,u,b)
            else:                    # marks: every extra edge must contain the marked points; common part of all extra edges per region
                full=((1<<u)-1)<<nf
                if len(b)==1: x=Fr(m[b[0]|full],fix[b[0]]) if u else Fr(1)
                else:
                    p,q=b; x=Fr(m[p|full]*(m[q|full]-(p==q)),fix[p]*(fix[q]-(p==q))) if u else Fr(1)
            if x: r[orb(up(m,nf+u))]+=a*x
    return r
tags=open(fn+".tag").read().split("\n")[:-1]; R=np.memmap(fn+".bin",dtype=float,mode="r").reshape(-1,len(ty)); assert len(R)==len(tags)
fam=defaultdict(list)
for i,t in enumerate(tags): fam[t.split(":")[0].rstrip("0123456789")].append(i)
for f,L in fam.items():
    worst=0; pick=rng.sample(L,min(cap,len(L)))
    for i in pick:
        name,arg=tags[i].split(":"); arg=tuple(map(int,arg.split(","))) if name=="F" else tuple(tuple(map(int,q.split(","))) for q in arg.split("|"))
        r=np.zeros(len(ty))
        for o,x in coefs(name,arg).items(): r[ix[o]]=float(x)
        worst=max(worst,np.abs(r-R[i]).max()/np.abs(r).max())
    print(f"  {f}: {len(L)} rows in file, {len(pick)} compared, max relative coefficient error {worst:.1e}",flush=True); assert worst<1e-9
