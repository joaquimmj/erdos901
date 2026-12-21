#!/usr/bin/env python3
"""Triple LP rooted at two vertices x, y (rows of rgen2.cpp), and the all-blue-edge cut with x first and y last (see blue2.py).
Usage: rlp2.py n v K dx dy c D [-v] [-thT]  : every other vertex has degree <= D, all pairs covered"""
import subprocess, os, sys, tempfile, time, pickle
from math import comb, factorial as F
import numpy as np
from rlp import RLP, H
from rcrit2 import MON
import blue2
pc=lambda m:(m&1)+(m>>1&1)
def can(t):
    m=(t[0]>>4&3,t[0]>>2&3,t[0]&3); p=((0,t[2],t[3]),(t[2],0,t[4]),(t[3],t[4],0))
    return min((m[a]*16+m[b]*4+m[c],t[1],p[a][b],p[a][c],p[b][c]) for a,b,c in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)))
class RLP2(RLP):
    def __init__(s,n,v,K,dx,dy,c,D,w=0,d0=None,fam="CDQIPZ",parts=1):
        s.n,s.v,s.K,s.d,s.D=n,v,K,dx,D; W=s.W=v-2; d0=d0 if d0 is not None else -(-(v-1)//(n-1)); cn=s.cn=[K-dx-dy+c,dx-c,dy-c,c]
        with tempfile.TemporaryDirectory() as T:
            job=[(f,p,parts if f=="C" else 1) for f in fam for p in range(parts if f=="C" else 1)]
            ps=[subprocess.Popen([H+"/rgen2",str(n),str(v),str(w),str(K),str(dx),str(dy),str(c),str(d0),str(D),T+f"/{f}{p}",f,str(p),str(q)],stderr=subprocess.DEVNULL) for f,p,q in job]
            for p in ps: assert p.wait()==0
            s.tags=[];R=[]
            for f,p,q in job:
                l=open(T+f"/{f}{p}.tag").read().split("\n"); N=s.N=int(l[0]); s.ty=[tuple(map(int,x.split())) for x in l[1:N+1]]; s.tags+=[x for x in l[N+1:] if x]; R.append(np.fromfile(T+f"/{f}{p}.bin").reshape(-1,N+1))
            s.R=np.vstack(R)
        s.id={t:i for i,t in enumerate(s.ty)}; s.ot=[t for t in ((m,a,b,c_,e) for m in range(64) for a in range(n+1) for b in range(n+1-a) for c_ in range(n+1-a-b) for e in range(n+1-a)) if can(t) in s.id]
        s.Np=lambda m1,m2,i:s.id[can((m1*16+m2*5,i,0,0,n-pc(m2)-i))]; s.ir=lambda m1,m2:range(max(0,2*n-pc(m1)-pc(m2)-W),n-max(pc(m1),pc(m2))+1); s.eq=[]
        def eq(tag,items,c0):
            e=np.zeros(N+1); e[0]=c0
            for i,x in items: e[1+i]+=x
            s.eq.append((tag,e))
        ext={}
        for t in s.ot: ext.setdefault((t[0],t[1]+t[2]),[]).append((s.id[can(t)],1))
        for m1 in range(4):
            eq(f"S{m1}",[(s.Np(m1,m1,n-pc(m1)),1)],-cn[m1])
            for m2 in range(m1,4):
                eq(f"T{m1}{m2}",[(s.Np(m1,m2,i),1) for i in s.ir(m1,m2)],-cn[m1]*cn[m2])
                for i in s.ir(m1,m2):
                    if m1<m2: eq(f"Y{m1}{m2}:{i}",[(s.Np(m1,m2,i),1),(s.Np(m2,m1,i),-1)],0)
                    for m3 in range(4): eq(f"L{m1}{m2}{m3}:{i}",ext.get((16*m1+4*m2+m3,i),[])+[(s.Np(m1,m2,i),-cn[m3])],0)
        U=[]
        for t in s.ot:
            m1,m2,m3=t[0]>>4&3,t[0]>>2&3,t[0]&3; n1,n2,n3=n-pc(m1),n-pc(m2),n-pc(m3); i=t[1]+t[2]; b=comb(i,t[1])*comb(n1-i,t[3])*comb(n2-i,t[4])*comb(W-n1-n2+i,n3-t[1]-t[3]-t[4])
            if b<cn[m3]: e=np.zeros(N+1); e[1+s.id[can(t)]]-=1; e[1+s.Np(m1,m2,i)]+=b; U.append(e); s.tags.append("U:%d,%d,%d,%d,%d"%t)
        s.R=np.vstack([s.R,U]); s.act=None
    def tot3(s):
        for m,a,b,c,e in s.ot:
            n1,n2,n3=s.n-pc(m>>4&3),s.n-pc(m>>2&3),s.n-pc(m&3); q=[a,b,c,e,n1-a-b-c,n2-a-b-e,n3-a-c-e]; z=F(s.W)
            for x in q+[s.W-sum(q)]: z//=F(x)
            yield float(z)
OKM={'G':(0,2),'A':(0,1),'B':(0,2),'L':(0,1)}      # x (bit 0) is before everything, y (bit 1) after
def pre(M):
    """placement tables independent of K, degrees: g-tables and the moments of (a,b) at a pivot"""
    p="/tmp/blue3_%d_%d.pkl"%(M.n,M.v)
    if os.path.exists(p): return pickle.load(open(p,"rb"))
    n,W=M.n,M.W; T3=[(t,1+M.id[can(t)],z) for t,z in zip(M.ot,M.tot3())]; dup=lambda t:(t[0]>>2&3)==(t[0]&3) and t[2]==t[3]==0 and t[4]==n-pc(t[0]&3)-t[1]
    def ways(ks,t,i,q):
        mb=(t[0]>>4&3,t[0]>>2&3,t[0]&3)
        if any(mb[j] not in OKM[ks[j]] for j in range(3)): return 0
        return blue2.ways(ks,t,i,q,W,n,tuple(pc(m) for m in mb))
    res={}
    for i in range(W-n+2):
        for q in range(i+1,W-n+3):
            R=np.zeros((10,M.N+1)); g0=[comb(W-1-q,n-2)/comb(W,n),comb(W-1-q,n-3)/comb(W,n-1)]
            for e,(x,y,z) in enumerate(blue2.PM):
                if x+y+z==0: continue
                k=blue2.KIND[x,y,z]*2 if x+y+z==1 else 'A'*x+'B'*y+'L'*z
                for t,ix,tt in T3:
                    if x+y+z==1 and not dup(t): continue
                    w=ways('G'+k,t,i,q)
                    if w: R[e,ix]+=w/tt
            res[i,q]=(g0,R)
    U=[]
    for i in range(W):
        R=np.zeros((10,M.N+1)); c0=[[0]*4 for _ in range(10)]
        for q,k in ((1,'A'),(2,'B')):
            for m in OKM[k]: c0[q][m]=comb(i if k=='A' else W-1-i,n-1-pc(m))/comb(W,n-pc(m))
        for q,ks in ((3,'ABB'),(4,'AAA'),(5,'BBB'),(6,'AAB'),(7,'ABB'),(8,'AAA'),(9,'BBB')):
            for t,ix,tt in T3:
                if q<6 and not dup(t): continue
                mb=(t[0]>>4&3,t[0]>>2&3,t[0]&3)
                if any(mb[j] not in OKM[ks[j]] for j in range(3)) or t[1]<1: continue
                m,a,b,c,d=t; reg={7:a-1,6:b,5:c,3:d}
                for j in range(3): reg[4>>j]=n-pc(mb[j])-a-(b+c if j==0 else b+d if j==1 else c+d)
                f=[i,W-1-i]; w=1
                for r,x in reg.items():
                    S={ks[j] for j in range(3) if r>>(2-j)&1}
                    if not x: continue
                    if len(S)>1: w=0; break
                    z=0 if S=={'A'} else 1; w*=comb(f[z],x); f[z]-=x
                    if f[z]<0: w=0; break
                if w: R[q,ix]+=w/tt
        U.append((c0,R))
    pickle.dump((res,U),open(p,"wb")); return res,U
class Blue3(blue2.Blue2):
    def __init__(s,M,D=None):
        s.M=M; s.D=D=D or M.D; res,U=pre(M); cn=M.cn; n,W=M.n,M.W; s.T={}
        for k,(g0,R) in res.items(): R=R.copy(); R[0,0]=cn[0]*g0[0]+cn[2]*g0[1]; s.T[k]=R
        s.UU=[]
        for c0,R in U:
            R=R.copy(); R[0,0]=1
            for q in (1,2): R[q,0]=sum(cn[m]*c0[q][m] for m in range(4))
            s.UU.append(R)
        s.ab=[(a,b) for a in range(D+1) for b in range(D+1-a)]; s.piv=list(range(W-n+2)); s.con={}; s.U=[None]+s.UU
    def pivot(s,i,t1): return super().pivot(i,t1)
if __name__=="__main__":
    t0=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=[x for x in sys.argv if x[:3]=="-th"]; vb="-v" in sys.argv; M=RLP2(*a[:7],parts=4 if vb else 1)
    if vb: print("rows",M.R.shape,"%.0fs"%(time.time()-t0),flush=True)
    G=Blue3(M); G.th=float(o[0][3:]) if o else 1.; G.verb=vb; G.tol=1e-4
    if vb: print("tables %.0fs"%(time.time()-t0),flush=True)
    z,l,mu=M.run(cuts=G.cuts,verb=vb); print(*a,"th",G.th,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open","%.0fs"%(time.time()-t0),flush=True)
