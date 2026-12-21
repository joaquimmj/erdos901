# lp4.py v K [rounds] [nsample] : quadruple-level LP by cutting planes; excluded (float) as soon as the elastic slack is > 0
import sys, os, subprocess, time, numpy as np, highspy
from scipy.sparse import csr_matrix
np.seterr(all="ignore"); n=5
class LP4:
    def __init__(s,v,K,w=0,thr=1,ns=4000,name=""):
        s.v,s.K,s.w,s.ns,s.thr=v,K,w,ns,thr; s.dmin=-(-(v-1)//4); s.fn=f"g4/b{v}_{K}_{w}"; s.tmp=f"g4/s{v}_{K}{name}"; s.env=dict(os.environ,NT=str(thr))
        if not os.path.exists(s.fn+".ok"): subprocess.run(["./gen4","base","5",str(v),str(K),str(w),str(s.dmin),s.fn],check=True,capture_output=True,env=s.env); open(s.fn+".ok","w").close()
        s.ty=np.loadtxt(s.fn+".ty",dtype=int); s.N=N=len(s.ty); s.tags=open(s.fn+".tag").read().split("\n")[:-1]; s.R=np.fromfile(s.fn+".bin").reshape(-1,N)
        o=np.fromfile(s.fn+".ot",dtype=np.int32).reshape(-1,18); s.ot={r:(o[o[:,0]==r,1:17],o[o[:,0]==r,17]) for r in (1,2,3,4)}
        nz=[(t[1:]>0) for t in s.ty]; dist=[]    # number of distinct edges in each type
        for t in s.ty:
            sig=[tuple(k for k in range(1,16) if t[k] and k>>j&1) for j in range(4)]; dist.append(len(set(sig)))
        s.col=np.array([float(K)**d for d in dist]); s.dist=np.array(dist)
        m4,i4=s.ot[4]; m3,i3=s.ot[3]; key=lambda m: tuple(m); t3={tuple(m[:8]):i for m,i in zip(m3,i3)}; E={}
        for m,i in zip(m4,i4):
            q=tuple(m[:8]+m[8:]); E.setdefault(q,np.zeros(N))[i]+=1
        rows={}; 
        for q,e in E.items():
            e=e.copy(); e[t3[q]]-=K; e*=s.col; e/=np.abs(e).max(); rows[tuple(np.round(e,10))]=e
        s.E=np.array(list(rows.values())); one=np.zeros(N); one[s.ot[1][1][0]]=1.; s.one=s.ot[1][1][0]
        s.E=np.vstack([s.E,one*s.col/K]); s.rhs=np.r_[np.zeros(len(s.E)-1),1.]
        h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
        for q in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(q,1e-9)
        A=np.hstack([s.E,np.zeros((len(s.E),2))]); C=csr_matrix(A).tocsc(); lp=highspy.HighsLp(); lp.num_col_=N+2; lp.num_row_=len(A); lp.col_cost_=np.r_[np.zeros(N),1.,0.]
        lp.col_lower_=np.r_[np.zeros(N+1),-10.]; lp.col_upper_=np.r_[np.full(N+1,1e30),10.]; lp.row_lower_=s.rhs; lp.row_upper_=s.rhs; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp)
        s.R=s.R*s.col; sc=np.abs(s.R).max(1); s.R/=sc[:,None]; s.R[np.abs(s.R)<1e-12]=0; s.used=np.zeros(len(s.R),bool); s.act=[]; s.seed=0
    def add(s,rows):
        for r in rows: r=np.r_[r,1.,0.]; ix=np.nonzero(r)[0].astype(np.int32); s.h.addRow(0.,1e30,len(ix),ix,r[ix])
    def solve(s): s.h.run(); x=np.array(s.h.getSolution().col_value); s.x=x[:s.N]; return x[s.N],x[s.N+1]
    def pool(s,m):
        val=s.R@s.x; val[s.used]=0; j=np.argsort(val)[:m]; j=j[val[j]<-1e-7]; s.used[j]=True; s.add(s.R[j]); return len(j),val.min()
    def sep(s,keep):
        (s.x*s.col).tofile(s.tmp+".T"); s.seed+=1
        out=subprocess.run(["./gen4","sep","5",str(s.v),str(s.K),"1",str(s.dmin),s.tmp,s.tmp+".T",str(s.ns),str(s.seed),str(keep)],check=True,capture_output=True,text=True,env=s.env).stdout
        R=np.fromfile(s.tmp+".bin").reshape(-1,s.N)*s.col
        if len(R): R/=np.abs(R).max(1)[:,None]; R[np.abs(R)<1e-12]=0; s.add(R)
        return len(R)
if __name__=="__main__":
    v,K=int(sys.argv[1]),int(sys.argv[2]); T=float(sys.argv[3]) if len(sys.argv)>3 else 95; t0=time.time(); M=LP4(v,K); rng=np.random.default_rng(0); j=rng.choice(len(M.R),400,replace=False); M.used[j]=True; M.add(M.R[j]); it=0
    print(f"v={v} K={K} eq={len(M.E)} pool={len(M.R)} [{time.time()-t0:.0f}s]",flush=True)
    while time.time()-t0<T:
        z,_=M.solve(); it+=1
        if z>1e-7: print(f"v={v} K={K} EXCLUDED by level 4 (float), slack {z:.2e}, it={it} [{time.time()-t0:.0f}s]"); sys.exit()
        a,mn=M.pool(250); b=M.sep(100) if mn>-1e-3 else 0
        if it%5==1: print(f"  v={v} K={K} it={it} z={z:.1e} added {a}+{b} worst {mn:.1e} [{time.time()-t0:.0f}s]",flush=True)
        if a+b==0: print(f"v={v} K={K} feasible at level 4 with these rows, it={it}"); sys.exit()
    print(f"v={v} K={K} undecided, z={z:.1e} it={it} worst {mn:.1e} [{time.time()-t0:.0f}s]")
