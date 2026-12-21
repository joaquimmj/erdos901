#!/usr/bin/env python3
"""Floating-point version of the 'exponential cut' (see README.md).  For a uniform order the greedy all-blue edge g gives
   1 <= sum_g sum_{(v1,v2) in g} P(v1 first, v2 second in g, A, L),  A: some R last at v1 with R&g={v1}, L: some e last at v2 with e&g={v2}.
P(A and L) = P(A) - P(A, not L); P(A) <= 1-(1-x^(n-1))^r (association), and with a random priority on the rows R
   P(A, not L) >= sum_R x^(n-1) int_0^1 prod_R' (1-t x^(n-1-|R&R'-v1|)) prod_e (1-y^(n-1-|e&R|)) dt.
exp(-S) >= exp(-S0)(1+S0-S) makes the last bound linear in the numbers of edge triples of each Venn type."""
import numpy as np
def gl(m,a=0.,b=1.): x,w=np.polynomial.legendre.leggauss(m); return a+(b-a)*(x+1)/2,w*(b-a)/2
class Exp:
    def __init__(s,n,K,mx=24,my=16,mt=6):
        s.n,s.K=n,K; X,WX=gl(mx); u,wu=gl(my); t,wt=gl(mt); s.X,s.WX=X,WX
        x,q,t_=np.meshgrid(X,u,t,indexing="ij"); y=x+(1-x)*q; w=WX[:,None,None]*wu[None,:,None]*wt[None,None,:]*(1-x)
        s.x,s.y,s.t=x.ravel(),y.ravel(),t_.ravel(); s.w=w.ravel()*(1-s.y)**(n-2)*s.x**(n-1)
        with np.errstate(divide="ignore"):
            s.a=np.array([-np.log(1-s.t*s.x**(n-1-k)) for k in range(n-1)])         # T(1,0,0,k), k=0..n-2
            s.b=np.array([-np.log(1-s.y**(n-1-k)) for k in range(n)])               # T(0,1,1,k), k=0..n-1 ; last infinite
    def up(s,N1):
        """sum_g sum_v1 P(g first at v1, A) bound: value and derivative in N1 (concave)"""
        n,K=s.n,s.K; r=N1/(K*n); z=1-s.X**(n-1); f=K*n*s.WX*(1-s.X)**(n-1); return (f*(1-z**r)).sum(),(f*(-np.log(z)*z**r)).sum()/(K*n)
    def loss(s,N1,TA,TB):
        """lower bound of the loss, as a linear form: returns value, coefficients (cN1, cA[k], cB[k]) (valid for every hypergraph)"""
        n=s.n; m=n-1
        # weights capped at 1+S0 ; fixed point for S0 = average exponent
        S0=np.full(len(s.w),1.)
        for _ in range(60):
            a=np.minimum(s.a,1+S0); b=np.minimum(s.b,1+S0); S=(TA@a)/N1+(TB@b)/(m*N1); S0=.5*S0+.5*S
        a=np.minimum(s.a,1+S0); b=np.minimum(s.b,1+S0); e=s.w*np.exp(-S0)
        c1=m*(e*(1+S0)).sum(); cA=-m*(a@e); cB=-(b@e); return c1*N1+cA@TA+cB@TB,(c1,cA,cB)
if __name__=="__main__":
    import sys
    # test on an explicit hypergraph: edge list on stdin
    L=np.array([int(x) for x in sys.stdin.read().split()]); n=int(sys.argv[1]); E=[sum(1<<int(i) for i in r) for r in L.reshape(-1,n)]; K=len(E); pc=lambda x:bin(x).count("1"); N1=0; TA=np.zeros(n-1); TB=np.zeros(n)
    for g in E:
        for R in E:
            if pc(g&R)!=1: continue
            N1+=1
            for h in E:
                if h!=R and h&g==g&R: TA[pc(h&R)-1]+=1
                if pc(h&g)==1 and not h&g&R: TB[pc(h&R)]+=1
    M=Exp(n,K); u=M.up(N1)[0]; l=M.loss(N1,TA,TB)[0]; print("K",K,"N1",N1,"r",N1/K/n,"TA",TA,"TB",TB,"up %.4f loss %.4f F %.4f"%(u,l,u-l))
