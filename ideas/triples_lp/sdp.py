#!/usr/bin/env python3
"""LP rows (gen.cpp) + conditional Gram matrix PSD (one block, e1 split 2+3, outside 5+(v-10)) with Clarabel.
Adds rows for pair covering (--pairs) and integrality of degrees / pair degrees.
Usage: sdp.py n v [--pairs] [--K k0] [--one]"""
import argparse, subprocess, os, sys, time
from math import comb, sqrt
from collections import defaultdict
import numpy as np, scipy.sparse as sp, clarabel
H=os.path.dirname(os.path.abspath(__file__))
can=lambda t:(t[0],)+tuple(sorted(t[1:]))
class Model:
    def __init__(s,n,v,pairs=False,smin=None):
        s.n,s.v=n,v; smin=n if smin is None else smin
        out=subprocess.run([H+"/gen",str(n),str(v),str(smin)],capture_output=True,text=True).stdout.split("\n")
        s.N=N=int(out[0]); s.ty=[tuple(map(int,l.split())) for l in out[1:N+1]]; s.id={t:i for i,t in enumerate(s.ty)}
        s.R=[np.array(l.split()[1:],float) for l in out[N+1:] if l]     # [const*K, coefs]
        s.ot=[(p,q,r,t) for p in range(n+1) for q in range(n+1-p) for r in range(n+1) for t in range(n+1) if can((p,q,r,t)) in s.id]
        s.i0=max(0,2*n-v)
        s.extra(pairs)
    def Nv(s,i): return s.id[can((i,0,0,s.n-i))]
    def gram(s,I,O):
        """profiles, dict (a,b)->coef vector over types, and linear part E[x_e1 X_p] over types"""
        n=s.n; o=subprocess.run([H+"/gram",str(n),str(s.v),",".join(map(str,I)),",".join(map(str,O))],capture_output=True,text=True).stdout.split("\n")
        m=int(o[0]); P=[tuple(map(int,l.split())) for l in o[1:m+1]]; G=np.zeros((m,m,s.N))
        for l in o[m+1:]:
            if l:
                f=l.split(); a,b=int(f[0]),int(f[1]); k=s.id[can(tuple(map(int,f[2:6])))]; G[a,b,k]+=float(f[6])
                if a!=b: G[b,a,k]+=float(f[6])
        L=np.zeros((m,s.N)); mi=len(I); B=list(I)+list(O)
        for a,p in enumerate(P):
            i=sum(p[:mi]); w=1.
            for x,y in zip(B,p): w*=comb(x,y)
            L[a,s.Nv(i)]+=w/(comb(n,i)*comb(s.v-n,n-i))
        return P,G,L
    def quad(s,P,G,L,w1,c1,w2,c2):        # E[x_e (w1.X+c1)(w2.X+c2)] as [const*K, coefs]
        r=np.einsum('a,b,abk->k',w1,w2,G)+c1*(w2@L)+c2*(w1@L); return np.r_[c1*c2,r]
    def extra(s,pairs):
        n,v=s.n,s.v; out=0
        # vertices x (and y) inside/outside e1: degrees, pair degrees; cut with a marked pair
        seen=[]
        for I,O in (((1,n-1),(v-n,)),((n,),(1,v-n-1)),((1,1,n-2),(v-n,)),((1,n-1),(1,v-n-1)),((n,),(1,1,v-n-2))):
            P,G,L=s.gram(I,O); one=[j for j,x in enumerate(list(I)+list(O)) if x==1]
            if n==2: continue
            fs=[np.array([p[j] for p in P],float) for j in one[:2]]
            if len(one)>=2: fs.append(np.array([p[one[0]]*p[one[1]] for p in P],float)); fs.append(fs[0]-fs[2]); fs.append(fs[0]-fs[1]); fs.append(fs[0]+fs[1]-fs[2])
            for q,w in enumerate(fs):
                for k in range(-6,26): s.R.append(s.quad(P,G,L,w,-k,w,-k-1))
            if len(one)>=2 and pairs:
                lam=fs[2]; w0=np.zeros(len(P)); s.R.append(s.quad(P,G,L,lam,-1,w0,1))
                for k in range(len(P)):                      # x_e1 (lambda-1) X_p >= 0
                    u=np.zeros(len(P)); u[k]=1; s.R.append(s.quad(P,G,L,lam,-1,u,0))
        if pairs:                                            # (lambda-1)(f(S)-1) x_e , pair anywhere, any near-balanced S
            for xi in ((1,1),(1,0),(0,0)):
                for si in range(0,n+1):
                    for a in range(0,3):                     # number of marked vertices in S
                        pass
def run(M,K,verbose=False,obj=None,psd=True):
    n,N=M.n,M.N; sc=np.array([K*1.0]*N)*K   # y = T/(K*K)
    eqA=[];eqb=[]; e=np.zeros(N); e[M.Nv(n)]=1; eqA.append(e); eqb.append(K)
    e=np.zeros(N)
    for i in range(M.i0,n+1): e[M.Nv(i)]+=1
    eqA.append(e); eqb.append(K*K)
    for i in range(M.i0,n+1):
        e=np.zeros(N)
        for t in M.ot:
            if t[0]+t[1]==i: e[M.id[can(t)]]+=1
        e[M.Nv(i)]-=K; eqA.append(e); eqb.append(0)
    R=np.array(M.R); G=[R[:,1:],np.eye(N)]; h=[-R[:,0]*K,np.zeros(N)]
    for t in M.ot:
        i=t[0]+t[1]; c=comb(i,t[0])*comb(n-i,t[2])*comb(n-i,t[3])*comb(M.v-2*n+i,n-t[0]-t[2]-t[3])
        if c<K: e=np.zeros(N); e[M.id[can(t)]]-=1; e[M.Nv(i)]+=c; G.append(e[None]); h.append([0.])
    G=np.vstack(G)*sc; h=np.concatenate(h); d=np.maximum(np.abs(G).max(1),np.abs(h)); d[d==0]=1; G/=d[:,None]; h/=d
    A=np.array(eqA)*sc; b=np.array(eqb,float); d=np.maximum(np.abs(A).max(1),np.abs(b)); A/=d[:,None]; b/=d
    # variables: y, and slack z: maximise z with G y - h >= z ; PSD + ... >= z I  (z<=1): infeasible iff z*<0
    if psd and not hasattr(M,'S'):
        P,Gm,L=M.gram((n//2,n-n//2),(min(n,(M.v-n)//2),M.v-n-min(n,(M.v-n)//2))); M.S=(P,Gm,L)
    blocks=[sp.csc_matrix(np.hstack([A,np.zeros((len(A),1))])),sp.csc_matrix(np.hstack([-G,np.ones((len(G),1))]))]; rhs=[b,-h]
    cones=[clarabel.ZeroConeT(len(A)),clarabel.NonnegativeConeT(len(G)+1)]
    blocks.append(sp.csc_matrix(np.r_[np.zeros(N),1.][None])); rhs.append([1.])
    if psd:
        P,Gm,L=M.S; m=len(P)+1; cnt=[1.]+[max(1e-9,float(np.prod([comb(x,y) for x,y in zip((n//2,n-n//2,min(n,(M.v-n)//2),M.v-n-min(n,(M.v-n)//2)),p)]))) for p in P]
        cnt=[1.]+[sqrt(K*c/comb(M.v,n))+0.3 for c in cnt[1:]]
        rows=[];rb=[]
        for j in range(m):
            for i in range(j+1):
                f=(1 if i==j else sqrt(2))/(cnt[i]*cnt[j]); r=np.zeros(N+1); q=0.
                if i==0 and j==0: q=1.
                elif i==0: r[:N]=L[j-1]*sc/K
                else: r[:N]=Gm[i-1,j-1]*sc/K
                r*=f; q*=f
                if i==j: r[N]-=1
                rows.append(-r); rb.append(q)
        blocks.append(sp.csc_matrix(np.array(rows))); rhs.append(rb); cones.append(clarabel.PSDTriangleConeT(m))
    A_=sp.vstack(blocks).tocsc(); b_=np.concatenate([np.asarray(r,float) for r in rhs]); q=np.zeros(N+1); q[N]=-1
    st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_iter=200
    sol=clarabel.DefaultSolver(sp.csc_matrix((N+1,N+1)),q,A_,b_,cones,st).solve()
    return str(sol.status), -sol.obj_val_dual if hasattr(sol,'obj_val_dual') else -sol.obj_val, np.array(sol.x[:N])*sc, sol
if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("n",type=int); ap.add_argument("v",type=int); ap.add_argument("--pairs",action="store_true")
    ap.add_argument("--K",type=int); ap.add_argument("--no-psd",action="store_true"); ap.add_argument("--one",action="store_true"); a=ap.parse_args()
    M=Model(a.n,a.v,a.pairs); K=a.K or 20
    t=time.time()
    while True:
        st,z,x,_=run(M,K,psd=not a.no_psd); print(f"n={a.n} v={a.v} K={K} rows={len(M.R)}: {st} slack {z:.3e}  {time.time()-t:.0f}s",flush=True)
        if a.one or z>-1e-7: break
        K+=1
