# psd2.py: larger family of sum-of-squares rows.
#  A. fixed ordered pair (e1,e2) of type sg; for every subset R of the 4 regions, kernel prod_{r in R} (|e3∩e4∩r| - t_r u_r/m_r)  (tensor product of centred indicators: a Gram matrix)
#  B. nothing fixed: features (i,part) of ordered pairs (e1,e2), |e1∩e2|=i, part in {none, both, first only}: kernel 1, or |part∩part'| - |part||part'|/v
#  C. one edge e1 fixed, ... not used (needs 5 edges)
import numpy as np, itertools
class Psd2:
    def __init__(s,M):
        s.M=M; v=M.v; m,i=M.ot[4]; m=m.astype(int); D={}
        sg=np.stack([m[:,1]+m[:,5]+m[:,9]+m[:,13],m[:,2]+m[:,6]+m[:,10]+m[:,14],m[:,3]+m[:,7]+m[:,11]+m[:,15]],1); reg=np.c_[v-sg.sum(1),sg]
        t=np.stack([m[:,4+r]+m[:,12+r] for r in range(4)],1); u=np.stack([m[:,8+r]+m[:,12+r] for r in range(4)],1); c=np.stack([m[:,12+r] for r in range(4)],1); cen=c-t*u/np.maximum(reg,1)
        cd=lambda a: a@np.array([1,6,36,216]); st,su,ss=cd(t),cd(u),sg@np.array([1,6,36]); s.blk=[]
        for g in np.unique(ss):
            j0=np.nonzero(ss==g)[0]; rg=reg[j0[0]]
            for k in range(5):
                for R in itertools.combinations(range(4),k):
                    if any(rg[r]<2 for r in R): continue
                    co=np.ones(len(j0))
                    for r in R: co=co*np.where((t[j0,r]>0)&(t[j0,r]<rg[r])&(u[j0,r]>0)&(u[j0,r]<rg[r]),cen[j0,r],0)
                    # keep entries whose types are both non-trivial for all r in R (zero kernel otherwise)
                    ok=np.ones(len(j0),bool)
                    for r in R: ok&=(t[j0,r]>0)&(t[j0,r]<rg[r])&(u[j0,r]>0)&(u[j0,r]<rg[r])
                    if ok.any(): s.block(("A",tuple(int(q) for q in rg),R),st[j0][ok],su[j0][ok],co[ok],i[j0][ok])
        i12=m[:,3]+m[:,7]+m[:,11]+m[:,15]; i34=m[:,12]+m[:,13]+m[:,14]+m[:,15]; s.block(("B",0),i12,i34,np.ones(len(m)),i)
        both=lambda A,B: sum(m[:,k] for k in range(16) if A(k) and B(k)); P={0:lambda k:k&3==3,1:lambda k:k&3==1}; Q={0:lambda k:k&12==12,1:lambda k:k&12==4}; a=[];b=[];co=[];ii=[]
        for p in (0,1):
            for q in (0,1): A=both(P[p],lambda k:True); B=both(Q[q],lambda k:True); w=both(P[p],Q[q])-A*B/v; ok=(A>0)&(B>0); a.append((i12*2+p)[ok]); b.append((i34*2+q)[ok]); co.append(w[ok]); ii.append(i[ok])
        s.block(("B",1),np.concatenate(a),np.concatenate(b),np.concatenate(co),np.concatenate(ii))
    def block(s,name,a,b,co,i):
        k=np.unique(np.r_[a,b]); A,B=np.searchsorted(k,a),np.searchsorted(k,b); s.blk.append((name,k,A,B,co,i))
    def cuts(s,T,tol=1e-7,per=20):
        out=[]; w0=(0,None)
        for name,k,A,B,co,i in s.blk:
            n=len(k); X=np.zeros((n,n)); np.add.at(X,(A,B),co*T[i]); X=(X+X.T)/2; d=np.sqrt(np.maximum(np.diag(X),1e-9*s.M.K**4)); w,U=np.linalg.eigh(X/d/d[:,None])
            if w[0]<w0[0]: w0=(w[0],name)
            for q in range(min(per,n)):
                if w[q]<-tol: a=U[:,q]/d; r=np.zeros(s.M.N); np.add.at(r,i,co*a[A]*a[B]); out.append((r,name,a))
        return out,w0
if __name__=="__main__":
    import sys,pickle; from l4e import *; import gold
    E,v=gold.toft(); 
    for seed in (0,1,3):
        F,w=(E,v) if not seed else gold.split([tuple(sorted(e)) for e in E],v,seed); M=LP4(w,len(F)); T=gold.Tvec(M,[tuple(sorted(e)) for e in F]); P=Psd2(M); print(f"real example v={w} K={len(F)}: {len(P.blk)} blocks, largest {max(len(b[1]) for b in P.blk)}, smallest normalised eigenvalue {P.cuts(T)[1]}",flush=True)
    M=LP4(23,38); P=Psd2(M); T=np.array(pickle.load(open("g4/pe_23_38.pkl","rb"))["tags"][-1][1]); c,w=P.cuts(T); print("v=23 K=38 first optimum:",len(c),"cuts, worst",w)
