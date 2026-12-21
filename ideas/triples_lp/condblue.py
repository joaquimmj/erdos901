#!/usr/bin/env python3
"""All-blue edge cuts conditioned on an edge e0 at positions P (root x first).  At every pivot i the cheapest of
  p(a_i,b_i)  (degree 2, >= 1[a,b>=1] on a+b<=D)   or   sum_{g first at i} min(1, l_{second vertex of g})
Usage: condblue.py n v K d [npat] [-v] : with the cuts of blue2.py"""
import sys, time, numpy as np
from math import comb, factorial as F
from rlp import RLP, can
from rcrit2 import Crit2, best
from blue2 import Blue2
class CB(Crit2):
    npat=4000
    def __init__(s,M,D=None,seed=1):
        super().__init__(M,(0,),D or M.d,cond=True); n,W=M.n,M.W; C=np.array([[comb(a,b) if a>=b>=0 else 0 for b in range(n+2)] for a in range(M.v+1)],float)
        g=lambda A,b: C[np.maximum(A,0),b]*(A>=0) if b>=0 else np.zeros(A.shape); fr=lambda *a: F(a[0])/np.prod([float(F(q)) for q in a[1:]]) if min(a)>=0 else np.inf
        s.iq=[(i,q) for i in range(W-n+1) for q in range(i+1,W-n+2)]; I=np.array([x[0] for x in s.iq]); Q=np.array([x[1] for x in s.iq]); s.I=I; s.X=[]
        for r,m0,i0,P,Ds in s.G:
            n0=n-m0; R=W-n0; P=np.array(P)-1; ip=np.zeros((len(P),W),int); ip[np.arange(len(P))[:,None],P]=1; cum=np.cumsum(ip,1); ii=ip[:,I]; iq=ip[:,Q]; ltq=cum[:,Q]-iq; gt=n0-cum[:,Q]; oa=W-1-Q-gt; ob=Q-ltq-(1-ii)
            N1={};N2={}
            for k in M.ir(m0,0):
                bb=k-ii-iq; X=sum(np.where(bb==z,g(gt,z)*g(oa,n-2-z),0) for z in range(n-1))/(comb(n0,k)*comb(R,n-k))
                if X.any(): N1[M.Np(m0,0,k)]=X
            for t in M.ot:
                m,a,b,c,d=t
                if m>>2!=m0 or m>>1&1: continue
                nh=n-(m&1); g0,h0=n-a-b-d,nh-a-c-d; z=fr(n0,a,b,c,n0-a-b-c)*fr(R,d,g0,h0,R-d-g0-h0); X=0
                if not np.isfinite(z): continue
                for u in (0,1):
                    ok=(iq+u*ii==a)&((1-iq)+u*(1-ii)==d); b1=b-(1-u)*ii
                    if not ok.any(): continue
                    Y=sum(np.where(ok&(b1==y),g(gt,y)*g(oa,n-2-y),0) for y in range(n-1))
                    X=X+Y*g(ltq-ii,c)*g(ob,nh-1-u-c)
                if np.any(X): ix=M.id[can(t)]; N2[ix]=N2.get(ix,0)+X/z
            s.X.append((N1,N2))
    def cuts(s,T,num=25):
        rows=[];tags=[]; s.worst=0; L=s.lib[0]; v,W,n=s.M.v,s.M.W,s.M.n; np_=W-n+1
        for (r,m0,i0,P,Ds),(N1,N2) in zip(s.G,s.X):
            V=np.stack([np.full((len(P),v),T[i0])]+[sum(T[i]*X for i,X in D.items())+np.zeros((len(P),v)) for D in Ds]); A1=sum(T[i]*X for i,X in N1.items()); A2=sum(T[i]*X for i,X in N2.items()); use2=A2<A1; mn=np.where(use2,A2,A1); S=np.stack([mn[:,s.I==i].sum(1) for i in range(np_)],1)
            Sx=np.full((len(P),v),np.inf); Sx[:,1:1+np_]=S
            Qm=np.tensordot(L,V,1); val=np.minimum(Qm.min(0),Sx).sum(1)/T[i0]-s.th; o=np.argsort(val)[:8]; new=[]
            for j in o:
                for i in range(v):
                    p=best(V[:,j,i]/T[i0],s.D,False)
                    if p@V[:,j,i]<min(Qm[:,j,i].min(),Sx[j,i])-1e-5*T[i0] and all(np.abs(p-q).max()>1e-7 for q in new[-60:]): new.append(p)
            if new: L=np.vstack([L,new]); Qm=np.tensordot(L,V,1)
            mq=Qm.min(0); val=np.minimum(mq,Sx).sum(1)/T[i0]-s.th; ch=Qm.argmin(0); o=np.argsort(val)[:num]; s.worst=min(s.worst,val[o[0]])
            for j in o:
                if val[j]>-s.tol: break
                e=np.zeros(s.M.N+1); us=Sx[j]<mq[j]; p=L[ch[j]]*(~us)[:,None]; e[1+i0]+=p[:,0].sum()-s.th
                for c,D in enumerate(Ds):
                    for i,X in D.items(): e[1+i]+=X[j]@p[:,c+1]
                w=us[1+s.I]; w1=w&~use2[j]; w2=w&use2[j]
                for i,X in N1.items(): e[1+i]+=X[j][w1].sum()
                for i,X in N2.items(): e[1+i]+=X[j][w2].sum()
                rows.append(e); tags.append("K:%d:%s;%s;%s"%(m0,",".join(map(str,P[j])),"".join("S" if x else "p" for x in us),"".join("01"[int(x)] for x in use2[j])))
        s.lib[0]=L if len(L)<300 else np.vstack([L[:3],L[-297:]])
        if s.verb: print("   condblue worst %.4f cuts %d"%(s.worst,len(rows)),flush=True)
        return rows,tags
def solve(n,v,K,d,th=1.,verb=False,w=0,tol=1e-6,tl=1e9,D=None,d0=None):
    t0=time.time(); M=RLP(n,v,K,d,w,True,d0=d0,rootmax=D or d); z,l,mu=M.run()
    if z<-1e-8: return z,l,mu,M,[]
    B=Blue2(M,D); C=CB(M,D); B.th=C.th=th; B.tol=C.tol=tol; B.verb=C.verb=verb
    def cuts(T):
        if time.time()-t0>tl: return [],[]
        r,t=B.cuts(T)
        if r and B.last<th-1e-2: return r,t
        r2,t2=C.cuts(T); return r+r2,t+t2
    return M.run(cuts=cuts)+(M,[B,C])
if __name__=="__main__":
    t0=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=[x for x in sys.argv if x[:3]=="-th"]; th=float(o[0][3:]) if o else 1.
    z,l,mu,M,G=solve(*a[:4],th,"-v" in sys.argv,a[4] if len(a)>4 else 0); print(*a,"th",th,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open","%.0fs"%(time.time()-t0),"cuts",sum(t[0] in "JK" for t in M.tags),flush=True)
