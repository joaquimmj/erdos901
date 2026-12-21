#!/usr/bin/env python3
"""Local all-blue-edge inequality with the first THREE vertices i<q<r of the blue edge g (tables of tab.cpp), roots at any fixed positions.
a=#edges last at i, b=#edges first at i, l=#edges last at q avoiding i, m=#edges last at r avoiding i,q.  g all blue => a,l,m>=1.
For any phi_c (degree 2 in a,b,l,m ; one per class c=(i,q,r)) and psi (degree 3 in a,b) with
   psi(a,b) + sum_{g first at i} phi_{c(g)}(a,b,l_g,m_g) >= 1[some g first at i has a,l,m >= 1]   on all integer points,
E psi + sum_c E phi_c, summed over i, is >= 1 for a non-2-colourable hypergraph."""
import os, sys, subprocess, tempfile, hashlib, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","triples_lp"))
from rcrit2 import MON
CACHE=os.environ.get("TWO_ROOT_CACHE","/tmp/two_root_cache"); os.makedirs(CACHE,exist_ok=True)
PM=[(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(2,0,0,0),(1,1,0,0),(1,0,1,0),(1,0,0,1),(0,2,0,0),(0,1,1,0),(0,1,0,1),(0,0,2,0),(0,0,1,1),(0,0,0,2)]
def ntypes(M):
    two=hasattr(M,"cn") and len(M.cn)==4
    sp=(lambda m:(m>>4&3,m>>2&3,m&3)) if two else (lambda m:(m>>2&1,m>>1&1,m&1))
    if two: from rlp2 import can
    else: from rlp import can
    return [(M.id[can(t)],)+sp(t[0])+tuple(t[1:]) for t in M.ot], 2 if two else 1
def tables(M,pos):
    """(phi tables {(i,q,r): 15 x N}, psi tables v x 10 x N) for roots at positions pos ; independent of K and of the degrees"""
    ty,nr=ntypes(M); assert len(pos)==nr; txt="%d\n"%M.N+"\n".join(" ".join(map(str,t)) for t in ty)+"\n"; key="%d_%d_%s_%s"%(M.n,M.v,"_".join(map(str,pos)),hashlib.md5(txt.encode()).hexdigest()[:8]); p=os.path.join(CACHE,"t3_"+key+".npz")
    if not os.path.exists(p):
        with tempfile.TemporaryDirectory() as D:
            open(D+"/t","w").write(txt); subprocess.run([HERE+"/tab",D+"/t",D+"/o",str(M.n),str(M.v),str(nr)]+[str(x) for x in pos],check=True)
            a=np.fromfile(D+"/o.phi").reshape(-1,15,M.N); b=np.fromfile(D+"/o.psi").reshape(M.v,10,M.N); nz=np.where(np.abs(a).max(0).max(0)>0)[0]; np.savez(p+".%d.npz"%os.getpid(),a=a[:,:,nz],nz=nz,b=b); os.replace(p+".%d.npz"%os.getpid(),p)
    z=np.load(p); a=z["a"]; nz=z["nz"]; cl=[(i,q,r) for i in range(M.v) for q in range(i+1,M.v) for r in range(q+1,M.v-M.n+3)]; assert len(cl)==len(a)
    return cl,a,nz,z["b"]
class Local3:
    ncor=4; L0=.02
    """one placement of the roots.  pivot(i,t1) -> cut row [const|coef], value"""
    def __init__(s,M,pos,D):
        s.M,s.pos,s.D=M,pos,D; cl,s.a,s.nz,s.b=tables(M,pos); s.cl=cl; s.by={}
        for j,(i,q,r) in enumerate(cl):
            if s.a[j,0].any(): s.by.setdefault(i,[]).append(j)
        s.piv=sorted(s.by)
        s.ab=[(a,b) for b in range(D+1) for a in range(D+1-b)]; s.ix={x:j for j,x in enumerate(s.ab)}; s.B1=np.array([(a,b) for a,b in s.ab if b],int); lm=np.array([(l,m) for l in range(D) for m in range(D)],int); s.lm=lm
        P=np.repeat(s.B1,len(lm),0); Q=np.tile(lm,(len(s.B1),1)); s.pt=np.c_[P,Q]; s.ptu=np.repeat([s.ix[a,b] for a,b in s.B1],len(lm)); s.good=(s.pt[:,0]>0)&(s.pt[:,2]>0)&(s.pt[:,3]>0)
        s.sc=np.array([float(D)**sum(p) for p in PM]); s.V=np.prod(s.pt[:,None,:].astype(float)**np.array(PM)[None],2)/s.sc     # points x 15 (scaled monomials)
        s.sp=np.array([float(D)**sum(p) for p in MON]); s.W=np.array([[a**i*b**j for i,j in MON] for a,b in s.ab],float)/s.sp
    def groups(s,i,merge):
        """classes (q,r) of pivot i sharing one polynomial ; merge=0: none, else the gap r-q is grouped as 1,2,..,merge-1, >=merge"""
        J=s.by[i]
        if not merge: return np.arange(len(J)),len(J)
        k=[(s.cl[j][1],min(s.cl[j][2]-s.cl[j][1],merge)) for j in J]; u=sorted(set(k)); return np.array([u.index(x) for x in k]),len(u)
    def solve(s,i,t1,box=3.,tol=1e-5,merge=3,maxit=60,verb=False):
        """min of the local bound at pivot i for the pseudo-moments t1=[1,T] by a block interior point (all integer points at once).
        returns value, phi (one row of 15 per class), psi (10).  The result is made exactly valid by shifting the constant of psi."""
        J=s.by[i]; T=t1[1:]; mo=s.a[J]@T[s.nz]; mp=s.b[i]@T; mp=mp.copy(); mp[0]=1.; gr,nc=s.groups(i,merge); mom=np.zeros((nc,15)); np.add.at(mom,gr,mo)
        nB=len(s.B1); nl=len(s.lm); V=s.V; gd=s.good.reshape(nB,nl); ia=np.where(s.B1[:,0]>0)[0]; il=np.where((s.lm>0).all(1))[0]; nA=len(ia); V3=V.reshape(nB,nl,15); V2=V3[ia][:,il]; W0=s.W[[s.ix[a,0] for a in range(s.D+1)]]; WB=s.W[[s.ix[a,b] for a,b in s.B1]]; WA=WB[ia]; bB=s.B1[:,1].astype(float); bA=bB[ia]
        if not hasattr(s,"VV"): s.VV=(V[:,:,None]*V[:,None,:]).reshape(len(V),225); s.VV2=(V2[...,None]*V2[...,None,:]).reshape(-1,225)
        n1=nc*nB*nl; n2=nc*nA*len(il); npz=nB+nA; bp=np.r_[np.tile(box*s.sc,nc),box*s.sp,np.full(npz,50.)]; nx=len(bp); o1=15*nc; o2=o1+10; o3=o2+nB; c=np.r_[(mom/s.sc).ravel(),mp/s.sp,np.zeros(npz)]; Vt2=V2.reshape(-1,15).T
        def Ax(x):
            ph=x[:o1].reshape(nc,15); ps=x[o1:o2]; mu=x[o2:o3]; nu=x[o3:]; f1=(ph@V.T).reshape(nc,nB,nl)-mu[None,:,None]; f2=(ph@Vt2).reshape(nc,nA,-1)-nu[None,:,None]; return np.concatenate([f1.ravel(),f2.ravel(),W0@ps,WB@ps+bB*mu,WA@ps+(bA-1)*mu[ia]+nu,x,-x])
        k3=n1+n2; k4=k3+len(W0); k5=k4+nB; k6=k5+nA; b=np.zeros(k6+2*nx); b[k5:k6]=-1.; b[k6:]=np.r_[bp,bp]
        def At(l):
            l1=l[:n1].reshape(nc,nB*nl); l2=l[n1:k3].reshape(nc,-1); g=np.empty(nx); g[:o1]=(l1@V+l2@Vt2.T).ravel(); m=-l1.reshape(nc,nB,nl).sum((0,2)); q=-l2.reshape(nc,nA,-1).sum((0,2)); y3,y4,y5=l[k3:k4],l[k4:k5],l[k5:k6]
            g[o1:o2]=y3@W0+y4@WB+y5@WA; m=m+bB*y4; m[ia]+=(bA-1)*y5; g[o2:o3]=m; g[o3:]=q+y5; return g+l[k6:k6+nx]-l[k6+nx:]
        def factor(w):
            w1=w[:n1].reshape(nc,nB*nl); w2=w[n1:k3].reshape(nc,-1); H=(w1@s.VV+w2@s.VV2).reshape(nc,15,15); d=w[k6:k6+nx]+w[k6+nx:]; H[:,range(15),range(15)]+=d[:o1].reshape(nc,15); nz=10+npz; S=np.zeros((nz,nz)); X=np.zeros((nc,15,nz))
            w1=w1.reshape(nc,nB,nl); w2=w2.reshape(nc,nA,-1); X[:,:,10:10+nB]=-np.matmul(w1.transpose(1,0,2),V3).transpose(1,2,0); X[:,:,10+nB:]=-np.matmul(w2.transpose(1,0,2),V2).transpose(1,2,0)
            y3,y4,y5=w[k3:k4],w[k4:k5],w[k5:k6]; U=np.zeros((len(W0)+nB+nA,nz)); U[:len(W0),:10]=W0; U[len(W0):len(W0)+nB,:10]=WB; U[len(W0)+np.arange(nB),10+np.arange(nB)]=bB; U[len(W0)+nB:,:10]=WA; U[len(W0)+nB+np.arange(nA),10+ia]=bA-1; U[len(W0)+nB+np.arange(nA),10+nB+np.arange(nA)]=1.
            S=(U*np.r_[y3,y4,y5][:,None]).T@U; S[range(10,10+nB),range(10,10+nB)]+=w1.sum((0,2)); S[range(10+nB,nz),range(10+nB,nz)]+=w2.sum((0,2)); S[range(nz),range(nz)]+=d[o1:]
            Hi=np.linalg.inv(H); Y=Hi@X; S-=np.einsum("cij,cik->jk",X,Y,optimize=True); S[range(nz),range(nz)]*=1+1e-13; Si=np.linalg.inv(S)
            def sv(r): r1=r[:o1].reshape(nc,15,1); u=(Hi@r1); z=Si@(r[o1:]-np.einsum("cij,ci->j",X,u[:,:,0])); return np.r_[(u[:,:,0]-Y@z).ravel(),z]
            return sv
        x=np.zeros(nx); x[:o1:15]=2.; x[o1]=1.; x[o2:]=1.; l=None; al=lambda v,d: min(1.,1./max(1e-300,(-d/v).max()))
        for it in range(maxit):
            sl_=Ax(x)+b
            if l is None: l=(np.abs(c).max()+.1)*s.L0/sl_
            rd=c-At(l); m=len(sl_); mu=l@sl_/m; r=np.abs(rd).max()
            if verb: print("   ",it,"val %.5f mu*m %.1e rd %.1e"%(c@x,mu*m,r))
            if r<1e-6 and mu*m<tol: break
            w=l/sl_; sv=factor(w)
            def step(rc,rd):    # min c x : A^T dl = rd ; l ds + s dl = rc ; ds = A dx
                q=At(rc/sl_)-rd; dx=sv(q); dx+=sv(q-At(w*Ax(dx))); ds=Ax(dx); return dx,ds,(rc-l*ds)/sl_
            dx,ds,dl=step(-l*sl_,rd); ap,ad=al(sl_,ds),al(l,dl); sg=min(1.,max(1e-5,((sl_+ap*ds)@(l+ad*dl)/m/mu)**3)); tm=sg*mu; dx,ds,dl=step(tm-l*sl_-ds*dl*(min(ap,ad)>.05),rd); ap,ad=al(sl_,ds),al(l,dl)
            for _ in range(s.ncor):         # centrality correctors: push the outlying products back towards the target
                a1,a2=min(1.,ap*1.5+.1),min(1.,ad*1.5+.1); p=(sl_+a1*ds)*(l+a2*dl); t=np.where(p<.1*tm,.1*tm-p,np.where(p>10*tm,np.maximum(10*tm-p,-10*tm),0.)); d=step(t,np.zeros(nx)); n=(dx+d[0],ds+d[1],dl+d[2]); b1,b2=al(sl_,n[1]),al(l,n[2])
                if b1+b2<ap+ad+.02: break
                dx,ds,dl=n; ap,ad=b1,b2
            x=x+.99*ap*dx; l=l+.99*ad*dl
        s.its=it; ph=x[:o1].reshape(nc,15)/s.sc; ps=x[o1:o2]/s.sp; ps[0]+=s.violation(ph,ps)+1e-11; return ps@mp+(ph*mom).sum(),ph[gr],ps
    def violation(s,ph,ps):
        """largest violation of the local inequality over ALL integer points, for the given polynomials (mu, nu recomputed)"""
        val=(ph*s.sc)@s.V.T; nab=len(s.ab); mu=np.full(nab,np.inf); nu=np.full(nab,np.inf); np.minimum.at(mu,s.ptu,val.min(0)); g=s.good; np.minimum.at(nu,s.ptu[g],val[:,g].min(0)); p=(s.W*s.sp)@ps; w=0.
        for u,(a,b) in enumerate(s.ab):
            w=max(w,-(p[u]+(b*mu[u] if b else 0)))
            if a and b: w=max(w,1-(p[u]+(b-1)*mu[u]+nu[u]))
        return w
    def row(s,i,ph,ps):
        e=np.zeros(s.M.N+1); c=(ph[:,:,None]*s.a[s.by[i]]).sum((0,1)); e[1+s.nz]+=c; e[1:]+=ps@s.b[i]; e[0]+=ps[0]; return e
