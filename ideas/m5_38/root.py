# root.py v D K w : LP rooted at a vertex x of maximum degree D + concave chain rows with x first in the order.  (v,D) excluded if infeasible or theta<1
import sys, os, subprocess, time, numpy as np, highspy
from math import comb
from scipy.sparse import csr_matrix, vstack
from testx import canon, load
np.seterr(all="ignore"); n=5
class Root:
    def __init__(s,v,D,K,w):
        s.v,s.D,s.K=v,D,K; dmin=-(-(v-1)//4); fn=f"gx/r{v}_{D}_{w}"
        if not os.path.exists(fn+".done"): subprocess.run(["./genx","5",str(v),str(D),str(w),str(dmin),fn],check=True,capture_output=True); open(fn+".done","w").close()
        s.ty,s.tags,s.R=load(fn); s.id={t:i for i,t in enumerate(s.ty)}; s.N=N=len(s.ty)
        s.ot=[]
        for a in range(6):
            for b in range(6-a):
                for c in range(6-a-b):
                    for d in range(6):
                        m=s.reg(a,b,c,d)
                        if min(m)>=0: s.ot+=[(a,b,c,d,x) for x in range(8) if m[x]>0]
        E=[];rhs=[]
        for t,r in (((5,0,0,0,7),D),((5,0,0,0,0),K-D)): e=np.zeros(N); e[s.id[t]]=1; E.append(e); rhs.append(float(r))
        for i in range(max(0,10-v),6):
            for xs in (0,1,3):
                p=s.pair(i,xs)
                if p is None: continue
                for z,c in ((1,D),(0,K-D)):
                    e=np.zeros(N)
                    for t in s.ot:
                        if t[0]+t[1]==i and (t[4]&3)==xs and (t[4]>>2)==z: e[s.id[canon(s.reg(*t[:4]),t[4])]]+=1
                    e[p]-=c; E.append(e); rhs.append(0.)
        U=[]
        for t in s.ot:
            i=t[0]+t[1]; m=[v-10+i,5-i,5-i,i]; xs=t[4]&3; m[xs]-=1; q=list(s.reg(*t[:4])); q[t[4]]-=1; b=comb(m[0],q[4])*comb(m[1],q[5])*comb(m[2],q[6])*comb(m[3],q[7])
            if b<30: e=np.zeros(N); e[s.pair(i,xs)]+=b; e[s.id[canon(s.reg(*t[:4]),t[4])]]-=1; U.append(e)
        s.E,s.rhs,s.U=np.array(E),np.array(rhs),np.array(U)
        s.col=np.array([K*K if t[0]<5 else K for t in s.ty],float)     # column scaling
        A=np.vstack([s.R,s.U])*s.col; sc=np.abs(A).max(1); A=A[sc>0]/sc[sc>0][:,None]; A[np.abs(A)<1e-13]=0
        B=s.E*s.col; sb=np.abs(B).max(1); B=B/sb[:,None]; m,k=len(A),len(B)
        C=csr_matrix(np.vstack([np.hstack([A,np.ones((m,1)),np.zeros((m,1))]),np.hstack([B,np.zeros((k,2))])])).tocsc()
        h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
        for o in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(o,1e-9)
        lp=highspy.HighsLp(); lp.num_col_=N+2; lp.num_row_=m+k; lp.col_cost_=np.r_[np.zeros(N),1.,0.]; lp.col_lower_=np.r_[np.zeros(N+1),-10.]; lp.col_upper_=np.r_[np.full(N+1,1e30),10.]
        lp.row_lower_=np.r_[np.zeros(m),s.rhs/sb]; lp.row_upper_=np.r_[np.full(m,1e30),s.rhs/sb]; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp)
    def reg(s,a,b,c,d): return (s.v-15+2*a+b+c+d,5-a-b-c,5-a-b-d,b,5-a-c-d,c,d,a)
    def ix(s,a,b,c,d,x):
        m=s.reg(a,b,c,d); return None if min(m)<0 or m[x]<=0 else s.id[canon(m,x)]
    def pair(s,i,xs): return s.ix(i,0,0,5-i,{0:0,1:1,2:6,3:7}[xs])
    def run(s):
        s.h.run(); x=np.array(s.h.getSolution().col_value); return x[s.N],x[s.N+1],x[:s.N]*s.col
class ChainX:
    """x first; f avoids x. a (b) = 1 if x in e1 (e2). bound on the expected number of blue edges, linear in T"""
    def __init__(s,M,G=60):
        s.M=M; g=(np.arange(G)+.5)/G; a,b=np.meshgrid(np.arange(G),np.arange(G),indexing="ij"); ok=a<=b; s.G,s.g,s.a=G,g,a[ok]; s.t1,s.t2=g[a[ok]],g[b[ok]]
        s.w=20*(1-s.t2)**3/G**2*np.where(a[ok]==b[ok],.5,1.); s.N1=[M.pair(1,0),M.pair(1,2)]
        s.S=[(a,b,q,M.ix(0,1,1,q+(a&b),2*a+4*b)) for a in (0,1) for b in (0,1) for q in range(5-max(a,b))]; s.S=[z for z in s.S if z[3] is not None]
        N=M.N; s.d0,s.d1,s.d00,s.d01=[np.zeros(N) for _ in range(4)]; s.d0[M.id[(5,0,0,0,0)]]=5; s.d1[M.id[(5,0,0,0,7)]]=4
        for i in range(6):
            if M.pair(i,0) is not None: s.d00[M.pair(i,0)]+=i
            if M.pair(i,1) is not None: s.d01[M.pair(i,1)]+=i
    def row(s,T):
        M=s.M; Kf=M.K-M.D; t1,t2=s.t1,s.t2; q=[t1**4,t1**3]; n0=[T[i]/(5*Kf) for i in s.N1]; l=[np.log1p(-z) for z in q]; e=np.exp(n0[0]*l[0]+n0[1]*l[1]); B=[-l[0]*e,-l[1]*e]; A=1-e-B[0]*n0[0]-B[1]*n0[1]
        W=q[0]*T[s.N1[0]]+q[1]*T[s.N1[1]]; cb={}   # average class profile seen from e1, weighted by its probability
        for a,b,z,i in s.S: cb[b,z]=cb.get((b,z),0)+q[a]*T[i]/(4*W+1e-30)
        lam={k:-np.log1p(-t2**(4-k[0]-k[1])) if 4-k[0]-k[1]>0 else None for k in cb}; ex=np.exp(-sum(lam[k]*cb[k] for k in cb if lam[k] is not None)); be={k:lam[k]*ex for k in cb if lam[k] is not None}; al=1-ex-sum(be[k]*cb[k] for k in be)
        for k in cb:
            if lam[k] is None: be[k]=np.maximum(1-al,be[k[0],0])
        nS=len(s.S); cC=np.zeros((3+nS,len(t1))); cC[0]=Kf*A*al
        for a in (0,1): cC[1+a]=(B[a]*al+A*be[a,0])/5
        for j,(a,b,z,i) in enumerate(s.S): cC[3+j]=(B[a]*be[b,0]+(q[a]*(be[b,z]-be[b,0]) if z else 0))/20
        c1=np.zeros_like(cC); c1[0]=Kf*A; c1[1]=B[0]/5; c1[2]=B[1]/5; c0=np.zeros_like(cC); c0[0]=Kf
        ids=s.N1+[z[3] for z in s.S]; st=np.r_[1.,T[ids]]; al3=np.stack([c0,c1,cC]); val=np.tensordot(st,al3,axes=(0,1)); ar=val.argmin(0); cf=al3[ar,:,np.arange(len(t1))]*s.w[:,None]; byt=np.bincount(s.a,val.min(0)*s.w,s.G)
        t=s.g; nv=M.v-1; m0,m1=s.d0@T/nv,s.d1@T/nv; L0,L1,R0=np.log1p(-t**4),np.log1p(-t**3),np.log1p(-(1-t)**4); e=np.exp(m0*L0+m1*L1); X0,X1=-L0*e,-L1*e; XA=1-e-X0*m0-X1*m1; e=np.exp(m0*R0); Y0=-R0*e; YA=1-e-Y0*m0
        k=[nv*XA*YA/s.G,(XA*Y0+X0*YA)/s.G,X1*YA/s.G,X0*Y0/s.G,X1*Y0/s.G]; vec=[s.d0,s.d1,s.d00,s.d01]; vv=k[0]+sum(c*(u@T) for c,u in zip(k[1:],vec)); use=vv<byt; keep=~use[s.a]
        co=cf[keep].sum(0); row=np.zeros(M.N); np.add.at(row,ids,co[1:]); const=co[0]+k[0][use].sum()
        for c,u in zip(k[1:],vec): row+=c[use].sum()*u
        return const+row@T,row,const
def solve(v,D,K,w):
    t0=time.time(); M=Root(v,D,K,w); C=ChainX(M); z,_,T=M.run(); t1=time.time()-t0
    if z>1e-7: return f"v={v} D={D} K={K}: LP INFEASIBLE slack {z:.1e} [{t1:.0f}s]"
    h=M.h; h.changeColBounds(M.N,0.,0.); h.changeColCost(M.N,0.); h.changeColCost(M.N+1,-1.); ub=9
    for it in range(60):
        x,row,c=C.row(T); r=np.r_[row*M.col,0.,-1.]; idx=np.nonzero(r)[0].astype(np.int32); h.addRow(-c,1e30,len(idx),idx,r[idx]); _,ub,T=M.run()
        if ub-C.row(T)[0]<2e-4 or ub<1: break
    d2=[sum(T[M.pair(i,q)]*c for q,c in ((0,.5),(1,1),(3,.5)) if M.pair(i,q) is not None) for i in range(5)]
    return f"v={v} D={D} K={K}: theta {'<' if ub<1 else '='} {ub:.4f} rounds={it+1} N0..4={np.round(d2,1).tolist()} [{time.time()-t0:.0f}s]"
if __name__=="__main__": print(solve(*map(int,sys.argv[1:5])),flush=True)
