#!/usr/bin/env python3
"""Triple LP rooted at a vertex of degree d: ../triples_lp/rlp.py with the rows of xgen.cpp (noise rows already dropped there)."""
import subprocess, os, sys, tempfile
from math import comb
import numpy as np, highspy
from scipy.sparse import csc_matrix
H=os.path.dirname(os.path.abspath(__file__))
def can(t):
    m=(t[0]>>2&1,t[0]>>1&1,t[0]&1); p=((0,t[2],t[3]),(t[2],0,t[4]),(t[3],t[4],0))
    return min((m[a]*4+m[b]*2+m[c],t[1],p[a][b],p[a][c],p[b][c]) for a,b,c in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)))
class RLP:
    def __init__(s,n,v,K,d,w=0,dmin=None,dmax=None,fam="all"):
        s.n,s.v,s.K,s.d=n,v,K,d; s.dmax=dmax; s.d0=d0=-(-(v-1)//(n-1)) if dmin is None else dmin; W=s.W=v-1
        def gen(D):
            subprocess.run([H+"/xgen",str(n),str(v),str(w),str(K),str(d),str(d0),D,fam]+([str(dmax)] if dmax else []),check=True,stderr=subprocess.DEVNULL)
        def read(D):
            f=open(D+".tag").read().split("\n"); N=s.N=int(f[0]); s.ty=[tuple(map(int,l.split())) for l in f[1:N+1]]; s.tags=[l for l in f[N+1:] if l]; s.R=np.fromfile(D+".bin").reshape(-1,N+1); return N
        c=os.environ.get("XCACHE")                               # optional directory where the rows are kept between runs
        if c:
            D="%s/r_%s"%(c,"_".join(map(str,(n,v,w,K,d,d0,dmax,fam))))
            if not os.path.exists(D+".ok"): gen(D); open(D+".ok","w").close()
            N=read(D)
        else:
            with tempfile.TemporaryDirectory() as D: gen(D+"/r"); N=read(D+"/r")
        s.id={t:i for i,t in enumerate(s.ty)}; s.ot=[(m,a,b,c,e) for m in range(8) for a in range(n+1) for b in range(n+1-a) for c in range(n+1-a) for e in range(n+1-a) if can((m,a,b,c,e)) in s.id]
        s.Np=lambda m1,m2,i:s.id[can((m1*4+m2*3,i,0,0,n-m2-i))]; s.ir=lambda m1,m2:range(max(0,2*n-m1-m2-W),n-max(m1,m2)+1)
        cn=[K-d,d]; s.cn=cn; s.eq=[]
        def eq(tag,items,c):
            e=np.zeros(N+1); e[0]=c
            for i,x in items: e[1+i]+=x
            s.eq.append((tag,e))
        eq("S0",[(s.Np(0,0,n),1)],-cn[0]); eq("S1",[(s.Np(1,1,n-1),1)],-cn[1])
        for m1 in(0,1):
            for m2 in(0,1):
                if m1<=m2: eq(f"T{m1}{m2}",[(s.Np(m1,m2,i),1) for i in s.ir(m1,m2)],-cn[m1]*cn[m2])
                for i in s.ir(m1,m2):
                    if m1<m2: eq(f"Y{i}",[(s.Np(m1,m2,i),1),(s.Np(m2,m1,i),-1)],0)
                    if m1<=m2:
                        for m3 in(0,1): eq(f"L{m1}{m2}{m3}:{i}",[(s.id[can(t)],1) for t in s.ot if t[0]==4*m1+2*m2+m3 and t[1]+t[2]==i]+[(s.Np(m1,m2,i),-cn[m3])],0)
        U=[]
        for t in s.ot:
            m1,m2,m3=t[0]>>2&1,t[0]>>1&1,t[0]&1; n1,n2,n3=n-m1,n-m2,n-m3; i=t[1]+t[2]; b=comb(i,t[1])*comb(n1-i,t[3])*comb(n2-i,t[4])*comb(W-n1-n2+i,n3-t[1]-t[3]-t[4])
            if b<cn[m3]: e=np.zeros(N+1); e[1+s.id[can(t)]]-=1; e[1+s.Np(m1,m2,i)]+=b; U.append(e); s.tags.append("U:%d,%d,%d,%d,%d"%t)
        if U: s.R=np.vstack([s.R,U])
        s.act=None
    def add(s,rows,tags): s.R=np.vstack([s.R,rows]); s.tags+=tags; s.act=np.r_[s.act,np.arange(len(s.R)-len(rows),len(s.R))] if s.act is not None else None
    def solve(s,A):
        """dual LP on rows A: min lam.c + mu.c_eq, lam.R+mu.E <= 0 on unknowns, sum lam (scaled) <= 1; warm started when A grows"""
        N=s.N; sv=float(s.K**2); A=np.asarray(A)
        def cols(R,free):
            a=R[:,1:]*sv; c=R[:,0]; sc=np.maximum(np.abs(a).max(1),np.abs(c)); sc[sc==0]=1; a=a/sc[:,None]; a[np.abs(a)<1e-13]=0
            C=csc_matrix(np.vstack([a.T,np.full(len(R),0. if free else 1.)])); m=len(R); s.h.addCols(m,c/sc,np.full(m,-1e30 if free else 0.),np.full(m,1e30),C.nnz,C.indptr[:-1].astype(np.int32),C.indices.astype(np.int32),C.data); return sc
        if getattr(s,"h",None) is None:
            h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); h.setOptionValue("simplex_strategy",4)
            for k in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(k,1e-10)
            for i in range(N): h.addRow(-1e30,0.,0,np.array([],np.int32),np.array([],float))
            h.addRow(-1e30,1.,0,np.array([],np.int32),np.array([],float)); s.esc=cols(np.array([e for _,e in s.eq]),True); s.done=0; s.sc=np.zeros(0)
        if len(A)>s.done: s.sc=np.r_[s.sc,cols(s.R[A[s.done:]],False)]; s.done=len(A)
        s.h.setOptionValue("simplex_iteration_limit",5000); s.h.run()
        if s.h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:      # degenerate stall: cold dual simplex, then interior point
            for strat,sv_ in ((1,"simplex"),(1,"ipm")):
                s.h.clearSolver(); s.h.setOptionValue("simplex_strategy",strat); s.h.setOptionValue("solver",sv_); s.h.setOptionValue("simplex_iteration_limit",30000); s.h.run()
                if s.h.getModelStatus()==highspy.HighsModelStatus.kOptimal: break
            s.h.setOptionValue("simplex_strategy",4); s.h.setOptionValue("solver","simplex"); s.stalls=getattr(s,"stalls",0)+1
        x=np.array(s.h.getSolution().col_value); y=-np.array(s.h.getSolution().row_dual)[:N]; q=len(s.eq)
        return s.h.getObjectiveValue(),x[q:]/s.sc,x[:q]/s.esc,y*sv
    def run(s,add=400,verb=False,cuts=None,maxr=200):
        """active set; cuts(T) may return extra violated rows. returns margin, multipliers"""
        sc=lambda R:np.maximum(np.abs(R[:,1:]).max(1)*s.K**2,np.abs(R[:,0]))+1e-300
        if s.act is None: s.act=np.arange(0,len(s.R),max(1,len(s.R)//800))
        for r in range(maxr):
            z,l,mu,T=s.solve(s.act)
            if z<-1e-8: break
            val=(s.R[:,0]+s.R[:,1:]@T)/sc(s.R); bad=np.where(val<-1e-9)[0]; bad=np.setdiff1d(bad,s.act)
            if verb: print(r,"%.2e"%z,"rows",len(s.act),"violated",len(bad),"min %.1e"%val.min(),flush=True)
            if len(bad): s.act=np.r_[s.act,bad[np.argsort(val[bad])[:add]]]; continue
            if cuts is None: break
            rows,tags=cuts(T)
            if not len(rows): break
            s.add(np.array(rows),tags)
        s.T=T; return z,{s.tags[j]:x for j,x in zip(s.act,l) if x>0},{e[0]:x for e,x in zip(s.eq,mu)}
