# psd.py : square rows.  For a class s of fixed edges and two distinct marked vertices x,y in given regions of the fixed edges,
#   A2 (nf=2): sum over (e1,e2) of class s, x, y of ( sum over e3 of w[type(e1,e2,e3), x in e3, y in e3] )^2 >= 0
#   A0 (nf=0): sum over x!=y of ( sum over ordered (e1,e2) of w[|e1&e2|, region of x, region of y] )^2 >= 0
# Expanding the square gives ordered 4-tuples with repetition: a linear form in T.  Separation = negative eigenvectors of the matrix at T.
import numpy as np
class Psd:
    def __init__(s,M):
        s.M=M; m,ix=M.ot[4]; m=m.astype(np.int64); s.B=[]; bit=lambda c,j: c>>j&1
        t3=lambda keep: np.stack([sum(m[:,c] for c in range(16) if all(bit(c,e)==(q>>j&1) for j,e in enumerate(keep))) for q in range(1,8)],1)     # type of the 3 edges in keep
        w6=6**np.arange(7); a3=t3((0,1,2))@w6; b3=t3((0,1,3))@w6; f=t3((0,1,2))[:,[2,6]].sum(1); e12=f; e34=t3((2,3,0))[:,[2,6]].sum(1)
        def block(sel,name,cells,pf,qf):
            ty=np.nonzero(sel)[0]; P=[];Q=[];O=[];W=[]
            for c1,c2 in cells:
                mu=m[ty,c1]*(m[ty,c2]-(c1==c2)); g=mu>0
                if g.any(): t=ty[g]; P.append(pf(t,c1,c2)); Q.append(qf(t,c1,c2)); O.append(ix[t]); W.append(mu[g])
            if not P: return
            P,Q,O,W=map(np.concatenate,(P,Q,O,W)); u,inv=np.unique(np.r_[P,Q],return_inverse=True); s.B.append((name,u,inv[:len(P)],inv[len(P):],O,W.astype(float)))
        for r1 in range(4):
            for r2 in range(r1,4):
                cells=[(r1|h1<<2,r2|h2<<2) for h1 in range(4) for h2 in range(4)]
                for i in range(6): block(e12==i,("A2",i,r1,r2),cells,lambda t,c1,c2: (a3[t]*4+(c1>>2&1)*2+(c2>>2&1)),lambda t,c1,c2: (b3[t]*4+(c1>>3&1)*2+(c2>>3&1)))
        block(np.ones(len(m),bool),("A0",),[(a,b) for a in range(16) for b in range(16)],lambda t,c1,c2: e12[t]*16+(c1&3)*4+(c2&3),lambda t,c1,c2: e34[t]*16+(c1>>2)*4+(c2>>2))
    def vec(s,b,w): _,_,P,Q,O,W=b; return np.bincount(O,W*w[P]*w[Q],s.M.N)
    def sep(s,x,per=3,tol=1e-7):
        """rows (scaled, max 1) violated at the scaled point x, with (block name, labels, w) as tag"""
        M=s.M; T=np.maximum(x,0)*M.col; R=[]; tg=[]; lo=[]
        for b in s.B:
            nm,u,P,Q,O,W=b; n=len(u); A=np.bincount(P*n+Q,W*T[O],n*n).reshape(n,n); A=(A+A.T)/2; d=1/np.sqrt(np.maximum(np.diag(A),1e-3*np.diag(A).max()+1e-12)); l,V=np.linalg.eigh(A*d*d[:,None]); lo.append((l[0],nm,n))
            for k in range(per):
                if l[k]>-1e-6: break
                w=V[:,k]*d; w=np.round(w/np.abs(w).max(),6); r=s.vec(b,w)*M.col; r/=np.abs(r).max()
                if r@x<-tol: R.append(r); tg.append(("sq",nm,u,w))
        return np.array(R).reshape(-1,M.N),tg,sorted(lo)
if __name__=="__main__":
    import sys,pickle,time; from l4c import *
    v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP4(v,K); P=pickle.load(open(f"g4/pk_{v}_{K}.pkl","rb")); T=[t[1] for t in P["tags"] if t[0]=="o1"][-1]; t=time.time(); S=Psd(M); print("blocks",len(S.B),"sizes",[len(b[1]) for b in S.B],f"[{time.time()-t:.1f}s]"); t=time.time()
    x=T/M.col; R,tg,lo=S.sep(x); print(f"v={v} violated {len(R)} [{time.time()-t:.1f}s] lowest eigenvalues",lo[:8]); print("worst scaled violation",(R@x).min(),"base rows min slack",(M.R@x).min())
