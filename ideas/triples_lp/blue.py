#!/usr/bin/env python3
"""'All-blue edge' cuts for the LP rooted at x.  Order the vertices with x first, the rest at random; colour greedily: red unless this
completes a red edge.  No edge is red, so some edge g is blue, and EVERY vertex of g is the last vertex of some edge.  With
l_p = #edges whose last vertex is at position p, and g on positions p_1<...<p_n (x not in g):
   1 <= sum_i min( E[q(l_i)] , sum_{P, p_1=i} E[ x_{g at P} * p_P(l_{p_j}, l_{p_k}) ] ),   j<k<=n-1,
with q>=1[l>=1] on 0..D, p_P(a,b) >= 1[a>=1,b>=1] (degree 2, 0<=a,b<=D-1).  Everything is linear in the triple counts.
Usage: blue.py n v K d [--pairs] [--max] [-v] [--theta t]"""
import sys, time, numpy as np
from itertools import combinations
from math import comb, factorial as F
from rlp import RLP, can
import highspy
from rcrit2 import Crit2, best as best3
MON=[(0,0),(1,0),(0,1),(1,1),(2,0),(0,2)]
def best2(mom,D,cache={}):
    """polynomial p on MON minimising p.mom with p >= 1[a,b>=1] on {0..D}^2"""
    g=[(a,b) for a in range(D+1) for b in range(D+1)]; A=np.array([[float(a**i*b**j) for i,j in MON] for a,b in g]); lo=np.array([float(a>0 and b>0) for a,b in g]); sc=np.array([1.,D,D,D*D,D*D,D*D]); A=A/sc; m=6
    h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); lp=highspy.HighsLp(); lp.num_col_=m; lp.num_row_=len(g); lp.col_cost_=mom/sc/max(mom[0],1e-300); lp.col_lower_=-3*sc; lp.col_upper_=3*sc; lp.row_lower_=lo; lp.row_upper_=np.full(len(g),1e30)
    lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_=np.arange(len(g)+1)*m; lp.a_matrix_.index_=np.tile(np.arange(m),len(g)); lp.a_matrix_.value_=A.ravel(); h.passModel(lp); h.run()
    p=np.array(h.getSolution().col_value)/sc; p[0]+=max(0,(lo-(A*sc)@p).max())+1e-12; return p
class Blue:
    verb=False; th=1.0
    def __init__(s,M,D=None):
        n,v,W=M.n,M.v,M.W; s.M=M; s.D=(D or M.d)-1; N=M.N; R=W-n; ct=comb(W,n)
        fr=lambda *a: F(a[0])/np.prod([float(F(q)) for q in a[1:]]) if min(a)>=0 else np.inf
        P=np.array(list(combinations(range(W),n))); s.P=P; s.first=P[:,0]      # positions 0..W-1 of the vertices other than x
        # E[x_{g at P} l_{p_j}] : table m1[j][L], L = p_j - j
        s.m1={}; s.m2={}; s.m11={}
        for j in range(n-1):
            for L in range(R+1):
                r=np.zeros(N+1)
                for mf in (0,1):
                    for k in M.ir(0,mf):
                        r[1+M.Np(0,mf,k)]+=comb(j,k-1)*comb(L,n-mf-k)/(comb(n,k)*comb(R,n-mf-k)) if k>=1 else 0
                s.m1[j,L]=r/ct
        T0=[(t,1+M.id[can(t)]) for t in M.ot if t[0]<4]                        # g avoids x
        def tot(t): m,a,b,c,d=t; nf,nh=n-(m>>1&1),n-(m&1); return fr(n,a,b,c,n-a-b-c)*fr(R,d,nf-a-b-d,nh-a-c-d,R-nf-nh+a+b+a+c+d)
        T0=[(t,i,tot(t)) for t,i in T0]
        for j in range(n-1):
            for L in range(R+1):
                r=np.zeros(N+1)
                for (m,a,b,c,d),i,z in T0:
                    if a<1: continue
                    nf,nh=n-(m>>1&1),n-(m&1); w=comb(j,a-1)*comb(j-a+1,b)*comb(j-a+1-b,c)*comb(L,d) if j-a+1-b>=0 else 0
                    f0,h0=nf-a-b-d,nh-a-c-d
                    if w and L-d-f0>=0: r[i]+=w*comb(L-d,f0)*comb(L-d-f0,h0)/z
                s.m2[j,L]=r/ct
        s.U=Crit2(M,(0,),s.D+1,cond=False).U[0][1]; s.jk=[(j,k) for j in range(n-1) for k in range(j+1,n-1)]
        for j,k in s.jk:
            for Lj in range(R+1):
                for Lk in range(Lj,R+1):
                    r=np.zeros(N+1)
                    for (m,a,b,c,d),i,z in T0:            # f last at p_j, h last at p_k
                        nf,nh=n-(m>>1&1),n-(m&1); f0,h0=nf-a-b-d,nh-a-c-d; w=0
                        if Lj-d-f0<0 or a+b<1 or a+c<1: continue
                        o=comb(Lj,d)*comb(Lj-d,f0)*comb(Lk-d-f0,h0)
                        if not o: continue
                        for inh in (0,1):                 # is p_j in h too ; j earlier vertices, k-j-1 between (only h)
                            a1,b1=(a-1,b) if inh else (a,b-1)
                            if a1<0 or b1<0 or j-a1-b1<0: continue
                            for y in range(c):            # y of the c-1 other h-only vertices are earlier than p_j
                                w+=comb(j,a1)*comb(j-a1,b1)*comb(j-a1-b1,y)*comb(k-j-1,c-1-y)
                        if w: r[i]+=w*o/z
                    s.m11[j,k,Lj,Lk]=r/ct
        # classes of patterns: for each (j,k): (Lj,Lk)
        s.g0=np.zeros(N+1); s.g0[0]=(M.K-M.d)/ct
        # l_i unconditional: first and second moments
        s.l1=[];s.l2=[]
        for i in range(W):
            r=np.zeros(N+1); r[0]=(M.K-M.d)*comb(i,n-1)/comb(W,n)+M.d*comb(i,n-2)/comb(W,n-1); s.l1.append(r); q=np.zeros(N+1)
            for mf in (0,1):
                for mh in (0,1):
                    for k in M.ir(mf,mh):
                        if k<1: continue
                        nf,nh=n-mf,n-mh; w=comb(i,k-1)*comb(i-k+1,nf-k)*comb(i-nf+1,nh-k) if i-nf+1>=0 else 0
                        if w: q[1+M.Np(mf,mh,k)]+=w/(fr(W,k,nf-k,nh-k,W-nf-nh+k))
            s.l2.append(q)
    def value(s,T):
        t1=np.r_[1.,T]; n=s.M.n; g0=s.g0@t1; v1={q:r@t1 for q,r in s.m1.items()}; v2={q:r@t1 for q,r in s.m2.items()}; bp={}
        P=s.P; best=np.full(len(P),np.inf); arg=np.zeros(len(P),int)
        for c,(j,k) in enumerate(s.jk):
            tab=np.full((s.M.W-n+1,)*2,np.inf)
            for Lj in range(s.M.W-n+1):
                for Lk in range(Lj,s.M.W-n+1):
                    mom=np.array([g0,v1[j,Lj],v1[k,Lk],s.m11[j,k,Lj,Lk]@t1,v2[j,Lj],v2[k,Lk]]); p=best2(mom,s.D); bp[c,Lj,Lk]=p; tab[Lj,Lk]=p@mom
            x=tab[P[:,j]-j,P[:,k]-k]; m=x<best; best[m]=x[m]; arg[m]=c
        e=np.zeros(s.M.N+1); info=[]; tv=0
        for i in range(s.M.W-n+1):
            mom=np.array([1,s.l1[i]@t1,0,0,s.l2[i]@t1,0]); q=best1(mom,s.D+1); vq=q@mom; ix=np.where(s.first==i)[0]; vp=best[ix].sum()
            mo=s.U[i+1]@t1; p3=best3(mo,s.D+1,True); v3=p3@mo
            if v3<min(vq,vp): e+=p3@s.U[i+1]; info.append('C%d'%i); tv+=v3
            elif vq<=vp: e+=q[0]*np.eye(1,s.M.N+1)[0]+q[1]*s.l1[i]+q[4]*s.l2[i]; info.append("L%d"%i); tv+=vq
            else:
                tv+=vp; cl={}
                for z in ix: c=arg[z]; j,k=s.jk[c]; key=(c,int(P[z,j]-j),int(P[z,k]-k)); cl[key]=cl.get(key,0)+1
                for (c,Lj,Lk),mu in cl.items():
                    j,k=s.jk[c]; p=bp[c,Lj,Lk]; e+=mu*(p[0]*s.g0+p[1]*s.m1[j,Lj]+p[2]*s.m1[k,Lk]+p[3]*s.m11[j,k,Lj,Lk]+p[4]*s.m2[j,Lj]+p[5]*s.m2[k,Lk])
                info.append("P%d"%i)
        return tv,e," ".join(info)
    def cuts(s,T):
        tv,e,info=s.value(T); e=e.copy(); e[0]-=s.th
        if s.verb: print("   blue-edge sum %.4f"%tv,"".join(x[0] for x in info.split() if x[0].isalpha()),flush=True)
        return ([e],["H:"+info]) if e@np.r_[1.,T]<-1e-6 else ([],[])
def best1(mom,D):
    """q(a) = q0+q1 a+q2 a^2 >= 1[a>=1] on 0..D"""
    c=[np.array([0,1.,0,0,0,0]),np.array([1.,0,0,0,0,0])]
    for k in range(1,D): # tight at k,k+1 and 0 : general vertices
        pass
    q2=-1./D; c.append(np.array([0,1+1./D,0,0,q2,0]))        # a(D+1-a)/D
    return min(c,key=lambda q:q@mom)
if __name__=="__main__":
    t0=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; M=RLP(*a[:4],0,"--pairs" in sys.argv,rootmax="--max" in sys.argv); G=Blue(M,None if "--max" in sys.argv else M.K-1); G.verb="-v" in sys.argv
    if G.verb: print("setup %.0fs"%(time.time()-t0),flush=True)
    z,l,mu=M.run(verb=G.verb,cuts=G.cuts); print(*a,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open","%.0fs"%(time.time()-t0),flush=True)
