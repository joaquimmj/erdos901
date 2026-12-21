#!/usr/bin/env python3
"""Exponential cut with one marked vertex x of degree d placed first (x is red, never in the blue edge g), over the rooted triple LP (../triples_lp/rlp.py).
Flags: g avoids x ; R last at v1, R&g={v1} ; e last at v2, e&g={v2} ; R, e may contain x.  Per rank x of v1 the bound is the smaller of
the exponential cut and sum_v P(v critical | x) (association; majorised by a cubic polynomial in (#edges at v off x, codegree with x)).
Usage: rooted.py n v K d [w] [--max] [--nocrit] [-v]   (all pairs covered; --max: x has maximum degree)"""
import sys, os, time, subprocess, tempfile, numpy as np, highspy
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../triples_lp"); from rlp import RLP, can
from expcut import gl
from ipm import Margin
from theta_ipm import ipm
MON=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3)]
def majorant(G,pts,mom):
    """polynomial in (a,c), total degree <= 3, >= G on pts, minimising its value at the moments mom"""
    P=np.array(pts,float); D=np.array([max(P[:,0].max(),1),max(P[:,1].max(),1)]); q=P/D; A=np.array([q[:,0]**i*q[:,1]**j for i,j in MON]).T; sc=np.array([D[0]**i*D[1]**j for i,j in MON]); g=max(G.max(),1e-300)
    h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); m=len(MON)
    for j in range(m): h.addVar(-100.,100.); h.changeColCost(j,mom[j]/sc[j])
    ix=np.arange(m,dtype=np.int32)
    for r,b in zip(A,G/g): h.addRow(b,1e30,m,ix,r)
    h.run(); p=np.array(h.getSolution().col_value); p[0]+=max(0,(G/g-A@p).max())+1e-10; return p*g/sc
class Rooted:
    def __init__(s,n,v,K,d,w=0,rootmax=True,Hm=None,cross=True,crit=True,poly=True,mx=16,my=12,mt=4):
        s.L=L=RLP(n,v,K,d,w,True,rootmax=rootmax); s.n,s.v,s.K,s.d=n,v,K,d; s.crit=crit; s.Hm=Hm
        if Hm:
            from codrows import rows; R2,t2=rows(L,Hm); L.R=np.vstack([L.R,R2]); L.tags+=t2
            if cross:
                with tempfile.TemporaryDirectory() as td:
                    subprocess.run([H+"/cgen",str(n),str(v),"0",str(K),str(d),str(L.d0),str(d if rootmax is True else K),str(Hm),td+"/r"],check=True,stderr=subprocess.DEVNULL); q=open(td+"/r.tag").read().split("\n"); assert [tuple(map(int,l.split())) for l in q[1:L.N+1]]==L.ty; R3=np.fromfile(td+"/r.bin").reshape(-1,L.N+1); L.R=np.vstack([L.R,R3]); L.tags+=["cg "+l for l in q[L.N+1:] if l]
        N=s.N=L.N; s.sv=sv=float(K*K); m=n-1; s.G=K-d
        a=np.abs(L.R[:,1:]).max(1)*sv; ok=a>1e-8*np.maximum(1,np.abs(L.R[:,0])); s.ok=np.where(ok)[0]; s.A=L.R[ok][:,1:]*sv/a[ok][:,None]; s.A[np.abs(s.A)<1e-13]=0; s.c=L.R[ok][:,0]/a[ok]; s.drop=int((~ok).sum()); s.dropmin=(L.R[~ok][:,0]).min() if s.drop else 0
        s.E=np.array([e for _,e in L.eq])
        X,WX=gl(mx); u,wu=gl(my); t,wt=gl(mt); s.X,s.WX=X,WX; x,q,t_=np.meshgrid(X,u,t,indexing="ij"); y=x+(1-x)*q; s.sh=(mx,-1); s.x,s.y,s.t=x.ravel(),y.ravel(),t_.ravel(); s.w=(WX[:,None,None]*wu[None,:,None]*wt*(1-x)).ravel()*(1-s.y)**(n-2)
        id=L.id; tid=lambda t: id.get(can(t)); s.pr=[L.Np(0,mr,1) if 1 in L.ir(0,mr) else None for mr in (0,1)]      # pairs (g,R), |g&R|=1
        s.lin=[]                                                    # per mr: list of (index, multiplicity, exponent function)
        with np.errstate(divide="ignore"):
            for mr in (0,1):
                l=[]
                for m2 in (0,1):
                    for k in range(0,m+1):
                        p=m-m2-k
                        if p>=0:
                            i=tid((2*mr+m2,1,0,0,k))                # R' at v1 ; exclude R'=R
                            if i is not None and not (m2==mr and k==m-mr): l.append((i,float(m),-np.log(1-s.t*s.x**p)))
                            i=tid((2*mr+m2,0,1,1,k))
                            if i is not None: l.append((i,1.,-np.log(1-s.y**p) if p else np.full(len(s.x),np.inf)))
                s.lin.append(l)
        # moments sum_{v != x} a^i c^j, a = edges at v off x, c = codegree with x
        s.mom=[]; base=[v-1.,(K-d)*n*1.,d*(n-1.)]
        s.M=np.zeros((10,N+1)); s.M[0,0],s.M[1,0],s.M[2,0]=base
        for q,(m1,m2) in ((3,(0,0)),(4,(0,1)),(5,(1,1))):
            for i in L.ir(m1,m2): s.M[q,1+L.Np(m1,m2,i)]+=i
        for t in L.ot:
            q={0:6,1:7,3:8,7:9}.get(t[0])
            if q: s.M[q,1+id[can(t)]]+=t[1]
        s.pts=[(a_,c_) for D in range(L.d0,(d if rootmax is True else K-1)+1) for c_ in range(1,min(D,d,Hm or 99)+1) for a_ in [D-c_] if a_<=K-d]
        A=np.array([[(1-(1-xx**m)**a_*(1-xx**(m-1))**c_)*(1-(1-(1-xx)**m)**a_) for a_,c_ in s.pts] for xx in X]); s.C=A*WX[:,None]; s.nF=0
        s.poly=None
        from moments import Moments; s.mom3=Moments(L,d if rootmax is True else K,Hm)
        if poly:
            from rankpoly import RankPoly
            s.ip=[i for i in range(mx) if .12<X[i]<.75]; s.poly=RankPoly(L,X[s.ip])
        # matched pairs of rows R, R' at v1: P(no red row) >= exp(-al.r + gain/rmax)
        s.gain=[]; rm=d-1 if rootmax is True else K-1; rm=rm if rm%2 else rm+1-1
        s.rm=(rm-1 if rm%2==0 else rm)
        for m1 in (0,1):
            for m2 in (0,1):
                for k in range(0,m+1):
                    i=tid((2*m1+m2,1,0,0,k)); p,q=X**(m-m1),X**(m-m2); u=2*m-m1-m2-k-(m1*m2>0)*0
                    if i is None or (m1==m2 and k==m-m1) or m-m1-k<0 or m-m2-k<0: continue
                    both=X**(m-m1+m-m2-k); s.gain.append((i,.5*np.log((1-p-q+both)/((1-p)*(1-q)))/max(1,s.rm)))
    def F(s,T):
        s.lastT=T.copy(); return s.F_(T)
    def F_(s,T):
        """T in units of 1. returns value, linear majorant (constant, coefficients)"""
        n,m=s.n,s.n-1; nf=n*s.G; X=s.X; r=[max(T[i],1e-9) if i is not None else 1e-9 for i in s.pr]; f=nf*s.WX*(1-X)**m; al=[-np.log(1-X**m),-np.log(1-X**(m-1))]; gs=sum(T[i]*g_ for i,g_ in s.gain) if s.gain else 0.; ex=np.exp((-(al[0]*r[0]+al[1]*r[1])+gs)/nf); up=f*(1-ex); E=np.zeros((len(X),s.N+1)); E[:,0]=up+f*ex*gs/nf
        for i,g_ in s.gain: E[:,1+i]-=f*ex*g_/nf
        for mr in (0,1):
            if s.pr[mr] is not None: g=f*ex*al[mr]/nf; E[:,1+s.pr[mr]]+=g; E[:,0]-=g*r[mr]
        for mr in (0,1):
            if s.pr[mr] is None or r[mr]<1e-6: continue
            S0=np.ones(len(s.x)); den=m*r[mr]
            for _ in range(80):
                S=np.zeros(len(s.x))
                for i,mu,wt in s.lin[mr]:
                    if T[i]>0: S+=T[i]*mu*np.minimum(wt,1+S0)
                S0=.5*S0+.5*S/den
            e=s.w*s.x**(m-mr)*np.exp(-S0); sm=lambda z:z.reshape(s.sh).sum(1)
            # keep only nodes where the bound is positive
            E[:,1+s.pr[mr]]-=m*sm(e*(1+S0))
            for i,mu,wt in s.lin[mr]: E[:,1+i]+=mu*sm(e*np.minimum(wt,1+S0))
        t1=np.r_[1.,T]; val=E@t1; use=np.ones(len(X),bool)
        if s.crit:
            mo=s.M@t1; cr=np.array([majorant(c,s.pts,mo)@mo for c in s.C]); use=val<cr
        s.src=np.where(use,"u","h"); cur=np.where(use,val,cr) if s.crit else val.copy()
        if s.poly:
            for q,i in enumerate(s.ip):
                e,_=s.poly.at(q,T); e=e*s.WX[i]
                if e@t1<cur[i]-1e-9: E[i]=e; use[i]=True; s.src[i]="p"; cur[i]=e@t1
        s.cur=cur; out=E[use].sum(0)
        if not use.all(): p=majorant(s.C[~use].sum(0),s.pts,mo); out=out+p@s.M
        s.use=use; s.val=val; s.up=up; return out@t1,out
    def solve(s,verb=False,maxr=60,tol=2e-4,target=1.):
        """Kelley cutting planes on F, each LP by dense interior point after elimination of the equalities; returns an upper bound (floating)"""
        t0=time.time(); P=Margin(s.E,np.full(s.N,s.sv)); P.add(np.vstack([np.c_[s.c,s.A/s.sv],np.c_[np.zeros(s.N),np.eye(s.N)]])); A=P.A.copy(); A[:,-1]=0; b=P.b; nz=A.shape[1]
        tp,td,y,l=P.solve(stop=1e-7,maxit=40); s.T=y
        if td<0: return -9.,None
        cuts=[]; cb=[]; ub=9.; Tin=y; best=-9; T=y; val=A@np.r_[P.Z.T@(y/P.sv-P.y0),0.]+b; keep=np.zeros(len(A),bool); keep[np.argsort(val)[:1500]]=True
        for r in range(maxr):
            f,e=s.F(np.maximum(T,0)); g=e[1:]*s.sv; cuts.append(np.r_[g@P.Z,-1.]); cb.append(e[0]+g@P.y0); s.nF+=1
            if f>best: best=f; Tin=T
            if verb: print(r,"F %.5f best %.5f ub %.5f  %.0fs"%(f,best,ub,time.time()-t0),"rows",keep.sum(),"it",it if r else 0,"".join(s.src),flush=True)
            if ub<target-1e-5 or ub-best<tol: break
            for inner in range(20):
                AA=np.vstack([A[keep],np.array(cuts),np.r_[np.zeros(nz-1),-1.][None]]); bb=np.r_[b[keep],cb,3.]; x0=np.r_[P.Z.T@(Tin/P.sv-P.y0),0.]; xs,u2,lam,z,it=ipm(AA,bb,x0,tol=1e-4,maxit=50); vl=A[:,:-1]@xs[:-1]+b; bad=(vl<-1e-6)&~keep
                if np.isfinite(u2): ub=min(ub,u2)
                if ub<target-1e-5 or not bad.any(): break
                ix=np.where(bad)[0]; keep[ix[np.argsort(vl[ix])[:600]]]=True
            Tl=(P.y0+P.Z@xs[:-1])*P.sv; T=Tin+.35*(Tl-Tin) if r else Tl
        s.T=T; s.best=best; return ub,T
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; t0=time.time(); M=Rooted(*a[:4],w=a[4] if len(a)>4 else 0,rootmax="--max" in sys.argv,crit="--nocrit" not in sys.argv); z,T=M.solve("-v" in sys.argv)
    print(*a,"infeasible LP" if z==-9 else "max F %s%.4f"%("<= " if z<1-1e-6 else "",z),"EXCLUDED (floating)" if z<1-1e-6 else "open","rows",len(M.A),"dropped",M.drop,"cuts",M.nF,"%.0fs"%(time.time()-t0),flush=True)
