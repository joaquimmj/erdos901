#!/usr/bin/env python3
"""'Optimal window' algorithm.  A = {1..s} random vertices, the v-s others coloured at random with k red / kb blue; A is then coloured optimally.
State = counts  N[c,Z] = #edges e with e&A = Z and e\\A entirely of colour c  (Z subset of A, |Z|<n).
Failure <=> for every B subset of A : sum_{Z<=B} N[red,Z] + sum_{Z<=A-B} N[blue,Z] >= 1.
All moments of degree <= 3 of the state are linear in the triple counts T (types of ../triples_lp/lp3.py)."""
import sys, os, itertools, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","triples_lp"))
def ff(a,b):
    r=1.
    for i in range(b): r*=a-i
    return r if a>=b else 0.
def prob(regs,pat,s,k,kb,v):
    """probability that a random placement sends edge j to pattern pat[j]=(c,Z).  regs: mask (bit j = edge j) -> #vertices, all masks incl. 0"""
    reg=dict(regs); p=1.; left=v; m=len(pat)
    for a in range(s):
        M=sum(1<<j for j in range(m) if pat[j][1]>>a&1); q=reg.get(M,0)
        if q<=0: return 0.
        p*=q/left; left-=1; reg[M]-=1
    need=[0,0]
    for M,q in reg.items():
        if M and q:
            cs={pat[j][0] for j in range(m) if M>>j&1}
            if len(cs)>1: return 0.
            need[cs.pop()]+=q
    return p*ff(k,need[0])*ff(kb,need[1])/ff(left,sum(need)) if sum(need)<=left else 0.
class Window:
    def __init__(w,L,s,k,keep=None):
        """L: lp3.LP ; s: window size ; k: number of red outside"""
        w.L=L; w.s=s; n,v=L.n,L.v; w.k=k; w.kb=v-s-k; A=(1<<s)-1; w.A=A
        w.st=[(c,Z) for c in (0,1) for Z in range(1<<s) if not (Z==0 and c==1)]       # the two empty traces are merged into F
        if keep is not None: w.st=[x for x in w.st if x in keep]                    # moments of a sub-vector of the state only
        w.idx={x:i for i,x in enumerate(w.st)}
        if (0,0) in w.idx: w.idx[1,0]=w.idx[0,0]
        w.m=len(w.st)
        perms=list(itertools.permutations(range(s))); act=lambda p,Z:sum(1<<p[a] for a in range(s) if Z>>a&1)
        w.perm=[[w.idx[c,act(p,Z)] for c,Z in w.st] for p in perms]
        w.canm=lambda mo:min(tuple(sorted(g[i] for i in mo)) for g in w.perm)
        w.mon=sorted({w.canm(mo) for d in range(4) for mo in itertools.combinations_with_replacement(range(w.m),d)},key=lambda x:(len(x),x))
        w.orb=[sorted({tuple(sorted(g[i] for i in mo)) for g in w.perm}) for mo in w.mon]
        N=L.N; w.C=np.zeros((len(w.mon),N+2)); can=lambda t:(t[0],)+tuple(sorted(t[1:]))       # moment = C @ (1, K, T)
        real=lambda i:[w.st[i]] if w.st[i][1] else [(0,0),(1,0)]
        for r,mo in enumerate(w.mon):
            for pat in itertools.product(*[real(i) for i in mo]):
                if len(mo)==0: w.C[r,0]+=1
                elif len(mo)==1: w.C[r,1]+=prob({1:n,0:v-n},pat,s,w.k,w.kb,v)
                elif len(mo)==2:
                    for i in range(L.i0,n+1): w.C[r,2+L.Nv(i)]+=prob({3:i,1:n-i,2:n-i,0:v-2*n+i},pat,s,w.k,w.kb,v)
                else:
                    for t in L.ot:
                        a,b,c,d=t; R={7:a,3:b,5:c,6:d,1:n-a-b-c,2:n-a-b-d,4:n-a-c-d}; R[0]=v-sum(R.values()); w.C[r,2+L.id[can(t)]]+=prob(R,pat,s,w.k,w.kb,v)
    def feat(w,X):
        """symmetrised monomials at the integer points X (rows)"""
        X=np.asarray(X,float); out=np.zeros((len(X),len(w.mon)))
        for r,o in enumerate(w.orb):
            for mo in o:
                y=np.ones(len(X))
                for i in mo: y=y*X[:,i]
                out[:,r]+=y/len(o)
        return out
    def fails(w,X):
        X=np.asarray(X); ok=np.ones(len(X),bool)
        for B in range(1<<w.s):
            J=[i for i,(c,Z) in enumerate(w.st) if Z==0 or (c==0 and Z&~B==0) or (c==1 and Z&B==0)]; ok&=X[:,J].sum(1)>=1
        return ok
    def points(w,tot,big=()):
        """integer states of total <= tot, one per orbit, plus sparse larger ones"""
        P=set()
        for q in range(tot+1):
            for mo in itertools.combinations_with_replacement(range(w.m),q):
                P.add(w.canm(mo))
        for i in range(w.m):
            for j in range(i,w.m):
                for a in big:
                    for b in (0,)+tuple(big): P.add(w.canm((i,)*a+(j,)*b))
        X=np.zeros((len(P),w.m),int)
        for r,mo in enumerate(P):
            for i in mo: X[r,i]+=1
        return X
