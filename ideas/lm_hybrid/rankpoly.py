#!/usr/bin/env python3
"""Polynomial local inequalities at a fixed rank x of the first vertex v1 of g (rank version of ../triples_lp/blue2.py, with e&g={v2}):
a = #edges last at v1, b = #edges first at v1, l_g = #edges e last at the second vertex (rank y) of g with e&g={v2}.
For every phi_y (degree 2 in a,b,l), psi (degree 3 in a,b) with  sum_g phi_y(g)(a,b,l_g) + psi(a,b) >= 1[a>=1 and some l_g>=1],
sum_v P(v good | x) <= E[...], which is linear in the triple counts (rooted, root first)."""
import sys, os, numpy as np, highspy
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../triples_lp"); import blue2; from rlp import can
from blue2 import PM, KIND, MON
from expcut import gl
class RankPoly(blue2.Blue2):
    verb=False
    def __init__(s,M,X,my=6):
        """M: RLP object ; X: ranks"""
        s.M=M; s.D=M.d; D=s.D; n=M.n; N=M.N; s.X=np.asarray(X); u,wu=gl(my); s.ny=my; id=M.id
        s.ab=[(a,b) for a in range(D+1) for b in range(D+1-a)]; s.con={}; Z={'G':(0,0,1),'A':(1,0,0),'B':(0,1,1),'L':(1,1,0)}
        ot=[(t,1+id[can(t)]) for t in M.ot]
        def regs(t):
            m,a,b,c,d=t; mb=(m>>2&1,m>>1&1,m&1); r={7:a,6:b,5:c,3:d}
            for j in range(3): r[4>>j]=n-mb[j]-a-(b+c if j==0 else b+d if j==1 else c+d)
            return mb,r
        dup=lambda t:(t[0]>>1&1)==(t[0]&1) and t[2]==t[3]==0 and t[4]==n-(t[0]&1)-t[1]
        T3=[(t,ix)+regs(t) for t,ix in ot]; s.T={}; s.U=[None]*(len(X)+1)
        def prob(r,ks,z):
            p=1.
            for q,k in r.items():
                if k<0: return 0.
                if k: p*=sum(z[h] for h in range(3) if all(Z[ks[j]][h] for j in range(3) if q>>(2-j)&1))**k
            return p
        for ii,x in enumerate(X):
            for jj,(uu,w) in enumerate(zip(u,wu)):
                y=x+(1-x)*uu; w=w*(1-x); z=(x,y-x,1-y); R=np.zeros((10,N+1)); R[0,0]=n*(n-1)*(M.K-M.d)*w*(1-y)**(n-2)
                for e,(a,b,l) in enumerate(PM):
                    if a+b+l==0: continue
                    ks='G'+(KIND[a,b,l]*2 if a+b+l==1 else 'A'*a+'B'*b+'L'*l)
                    for t,ix,mb,r in T3:
                        if mb[0] or (a+b+l==1 and not dup(t)): continue
                        if any(mb[j] and ks[j]=='B' for j in (1,2)): continue
                        mi=sum(4>>j for j in range(3) if ks[j] in 'GAB'); base=sum(4>>j for j in range(3) if ks[j] in 'GL'); opt=[4>>j for j in range(3) if ks[j]=='B']; tot=0.
                        for sub in ([0],[0]+opt)[len(opt)>0] if len(opt)<2 else [0,opt[0],opt[1],opt[0]|opt[1]]:
                            if a+b+l==1 and b==1 and sub not in (0,opt[0]|opt[1]): continue
                            r2=dict(r); c=r2[mi]; r2[mi]-=1; c*=r2[base|sub]; r2[base|sub]-=1
                            if c>0: tot+=c*prob(r2,ks,z)
                        if tot: R[e,ix]+=w*tot
                s.T[ii,jj]=R
            R=np.zeros((10,N+1)); R[0,0]=M.v-1.
            for e,(i,j) in enumerate(MON):
                if i+j==0: continue
                ks='A'*i+'B'*j; full=ks+ks[-1]*(3-len(ks)); 
                for t,ix,mb,r in T3:
                    if any(mb[h] and full[h]=='B' for h in range(3)) or r[7]<1: continue
                    if i+j==2 and not dup(t): continue
                    if i+j==1 and not (dup(t) and t[1]==n-(t[0]>>2&1) and (t[0]>>2&1)==(t[0]&1)): continue
                    r2=dict(r); r2[7]-=1; p=prob(r2,full,(x,1-x,0.) )
                    R[e,ix]+=r[7]*p
            s.U[ii+1]=R
        s.piv=range(len(X))
    def at(s,ii,T): return s.pivot(ii,np.r_[1.,T])      # (linear form, polynomials)
