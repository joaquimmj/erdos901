#!/usr/bin/env python3
"""Cutting planes from the greedy colouring (Cherkashin-Kozik), added to the triple LP.
In every order of the vertices some vertex is last in an edge f and first in an edge g.  Fix an edge e0 on the positions P
(the rest at random).  With a_i = #f last at i, b_i = #g first at i:  x_e0 (sum_i min(a_i, b_i, a_i b_i) - 1) >= 0, and
a_i, b_i are pair counts, a_i b_i a triple count: a linear row in T for each choice of the bound at each position.
Usage: crit.py n v K [rounds] [--pairs]"""
import sys, numpy as np, time
from itertools import combinations
from math import comb, factorial as F
from lp3 import LP, can
class Crit:
    def __init__(s,M):
        n,v=s.n,s.v=M.n,M.v; s.M=M; R=v-n
        s.P=[p for p in combinations(range(v),n) if p<=tuple(sorted(v-1-x for x in p))]
        ip=np.zeros((len(s.P),v),int)
        for j,p in enumerate(s.P): ip[j,list(p)]=1
        s.ip=ip; lt=np.cumsum(ip,1)-ip; gt=n-lt-ip; pos=np.arange(v); ql=pos-lt; qg=v-1-pos-gt; s.lt,s.gt,s.ql,s.qg=lt,gt,ql,qg
        C=np.array([[comb(a,b) if a>=b>=0 else 0 for b in range(n+2)] for a in range(v+1)],float); g=lambda A,b: C[A,b] if b>=0 else np.zeros(A.shape)
        # A[s] : prob that f (|f&e0|=s) is last at i ; dict index -> array(pattern, position)
        s.A={};s.B={};s.AB={}
        for k in range(max(0,2*n-v),n+1):
            d=comb(n,k)*comb(R,n-k); ix=M.Nv(k)
            s.A[ix]=np.where(ip==1,g(lt,k-1)*g(ql,n-k),g(lt,k)*g(ql,n-k-1))/d; s.B[ix]=np.where(ip==1,g(gt,k-1)*g(qg,n-k),g(gt,k)*g(qg,n-k-1))/d
        for t in M.ot:
            a,b,c,d=t
            if a+d!=1: continue
            f0=n-1-b; g0=n-1-c              # vertices of f, g outside e0 (other than the common one)
            if a: z=F(n)//F(b)//F(c)//F(n-1-b-c)*F(R)//F(f0)//F(g0)//F(R-f0-g0); X=np.where(ip==1,g(lt,b)*g(gt,c)*g(ql,f0)*g(qg,g0),0)/z
            else: z=F(n)//F(b)//F(c)//F(n-b-c)*F(R)//F(f0)//F(g0)//F(R-f0-g0-1); X=np.where(ip==0,g(lt,b)*g(gt,c)*g(ql,f0)*g(qg,g0),0)/z
            ix=M.id[can(t)]; s.AB[ix]=s.AB.get(ix,0)+X
    def cuts(s,T,num):
        V=[sum(T[i]*X for i,X in D.items()) for D in (s.A,s.B,s.AB)]; ch=np.argmin(np.stack(V),0); val=np.minimum(np.minimum(V[0],V[1]),V[2]).sum(1)/T[s.M.Nv(s.n)]-1
        o=np.argsort(val)[:num]; rows=[];tags=[]
        for j in o:
            if val[j]>-1e-7: break
            e=np.zeros(s.M.N+2); e[2+s.M.Nv(s.n)]=-1
            for c,D in enumerate((s.A,s.B,s.AB)):
                m=ch[j]==c
                for i,X in D.items(): e[2+i]+=X[j][m].sum()
            rows.append(e); tags.append("G:%s;%s"%(",".join(map(str,s.P[j])),"".join("abm"[c] for c in ch[j])))
        return val[o[0]],rows,tags
def run(M,K,rounds,num=60,verb=True):
    G=Crit(M); t0=time.time()
    for r in range(rounds):
        z,mu,y=M.dual(K)
        if z<-1e-8: break
        w,rows,tags=G.cuts(y,num)
        if verb: print(f"round {r}: worst cut {w:.4f}  {time.time()-t0:.0f}s",flush=True)
        if not rows: break
        M.R=np.vstack([M.R,rows]); M.tags+=tags
    return z,mu
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; M=LP(a[0],a[1],1,"--pairs" in sys.argv); z,mu=run(M,a[2],a[3] if len(a)>3 else 30)
    print(a,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "not excluded",[t for t in mu if t[0]=="G"][:8])
