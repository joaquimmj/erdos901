#!/usr/bin/env python3
"""Brute force over ALL orders: moments of place2.py for every root position, and the local inequality (random valid z) on hypergraphs.
Usage: test_family.py n v seed [p ...]      (n=3 v=7 includes the Fano plane, not 2-colourable: every valid inequality must give >= 1)"""
import sys, itertools, random, numpy as np
from collections import Counter
from scipy.optimize import linprog
from xlp import RLP, can
from place2 import Place
from family import family, monos, moments
def tcounts(M,H,x):
    T=np.zeros(M.N); C=Counter()                     # T[type] = number of ordered triples of ONE orientation of the type
    for a,b,c in itertools.product(H,repeat=3):
        m=4*(x in a)+2*(x in b)+(x in c); A,B,G=a-{x},b-{x},c-{x}; i=len(A&B&G); C[(m,i,len(A&B)-i,len(A&G)-i,len(B&G)-i)]+=1
    for t,k in C.items(): T[M.id[can(t)]]=k
    return T
def stats(H,pos,v,i,third):
    """a, b, list of (q[,r], m, p) for the edges first at position i"""
    E=[sorted(pos[u] for u in e) for e in H]; a=sum(e[-1]==i for e in E); G=[e for e in E if e[0]==i]; out=[]
    for g in G:
        q,r=g[1],g[2]; m=sum(e[-1]==q and i not in e for e in E); p=sum(e[-1]==r and i not in e and q not in e for e in E); out.append((q,r,m,p))
    return a,len(G),out
def run(n,v,H,x,ps,rng):
    K=len(H); d=sum(x in e for e in H); D=max(sum(u in e for e in H) for u in range(v)); M=RLP(n,v,K,d,0,0,None,"C"); T=tcounts(M,H,x); t1=np.r_[1.,T]; W=v-1; oth=[u for u in range(v) if u!=x]
    col=any(all(0<sum(b>>u&1 for u in e)<n for e in H) for b in range(1<<v))
    for p in ps:
        P=Place(M,p); free=[i for i in range(v) if i!=p]; perms=list(itertools.permutations(oth)); 
        if len(perms)>6000: perms=rng.sample(perms,6000)
        ex=len(perms)==np.prod(np.arange(1,W+1)); 
        for gv in("m","mp") if n>3 or True else("m",):
            third="p" in gv
            for merge in(0,2):
                B=family(P,v,D,d,gv,merge); mo=moments(P,v,gv,merge); gm=monos("ab"+gv,2); pm=monos("ab",3); acc=[np.zeros(C.shape[0]) for _,_,C in mo]
                from family import classes
                cl=[{sp:c for c,cc in enumerate(classes(n,v,i,third,merge)) for sp in cc} for i,_,_ in mo]; tot=0
                zs=[]
                for A,lo,C,i in B:                       # a valid z minimising a random perturbation of the value
                    c=C@t1; r=linprog(c+.02*np.abs(c).max()*0+1e-3*rng.gauss(0,1)*c,A_ub=-A,b_ub=-lo,bounds=(-50,50),method="highs"); zs.append(r.x)
                bad=0; mn=9
                for perm in perms:
                    pos={x:p}; pos.update({u:f for u,f in zip(perm,free)}); w=0.
                    for j,(i,nc,C) in enumerate(mo):
                        a,b,L=stats(H,pos,v,i,third); val=dict(a=a,b=b); vec=np.zeros(C.shape[0]); o=len(gm)*nc
                        for e,m_ in enumerate(pm): vec[o+e]=np.prod([val[k] for k in m_]) if m_ else 1.
                        for q,r,m,pp in L:
                            u=dict(a=a,b=b,m=m,p=pp); c=cl[j][(q,r) if third else (q,)]; vec[c*len(gm):(c+1)*len(gm)]+=[np.prod([u[k] for k in m_]) if m_ else 1. for m_ in gm]
                        acc[j]+=vec; sc=np.r_[np.tile([float(D)**len(m_) for m_ in gm],nc),[float(D)**len(m_) for m_ in pm]]; f=(vec/sc)@zs[j][:len(vec)]; ind=a>=1 and any(m>=1 and (pp>=1 or not third) for _,_,m,pp in L); bad+=f<ind-1e-6; w+=f
                    mn=min(mn,w)
                err=max(np.abs(ac/len(perms)-C@t1).max() for ac,(_,_,C) in zip(acc,mo)); val=sum((C@t1)@z for (A,lo,C,i),z in zip(B,zs))
                print(f"n={n} v={v} K={K} d={d} D={D} p={p} {gv} merge={merge} 2-col {col} orders {len(perms)}{'(all)' if ex else ''} moment err {err:.1e} local violations {bad} best bound {val:.4f} min over orders {mn:.4f}",flush=True)
                if ex: assert err<1e-8
                assert bad==0 and (col or val>1-1e-6)
if __name__=="__main__":
    n,v,seed=map(int,sys.argv[1:4]); rng=random.Random(seed); ps=list(map(int,sys.argv[4:])) or range(v)
    if n==3 and v==7 and seed==0: H=[frozenset((i%7,(i+1)%7,(i+3)%7)) for i in range(7)]
    else:
        al=list(itertools.combinations(range(v),n))
        while True:
            H=[frozenset(e) for e in rng.sample(al,rng.randint(7,12))]
            if seed%2==0 or n>3 or not any(all(0<sum(b>>u&1 for u in e)<n for e in H) for b in range(1<<v)): break
    run(n,v,H,rng.randrange(v),ps,rng)
