# integ.py: integrality rows and distinctness rows.
#  fixed ordered pair (e1,e2) of type sg.  L = sum_t a_t N_t (integer a), N_t = number of e3 of type t:            sum_{(e1,e2)} (L-k)(L-k-1) >= 0
#  same with a vertex x of region r: L(x) = sum_t a_t n_t(x), n_t(x) = number of e3 of type t containing x:         sum_{(e1,e2)} sum_{x in r} (L-k)(L-k-1) >= 0
#  distinctness: number of e4 with given occupancy of the cells of (e1,e2,e3) <= number of such 5-sets, i.e. T4[m] <= W(m) T3[m]
import numpy as np
from math import comb
class Integ:
    def __init__(s,M):
        s.M=M; v,K=M.v,M.K; m,i=M.ot[4]; m=m.astype(int); m3,i3=M.ot[3]; m3=m3.astype(int); s.blk=[]
        sg=np.stack([m[:,1]+m[:,5]+m[:,9]+m[:,13],m[:,2]+m[:,6]+m[:,10]+m[:,14],m[:,3]+m[:,7]+m[:,11]+m[:,15]],1); reg=np.c_[v-sg.sum(1),sg]; cd=lambda a:a@np.array([1,6,36,216]); ss=sg@np.array([1,6,36])
        t=np.stack([m[:,4+r]+m[:,12+r] for r in range(4)],1); u=np.stack([m[:,8+r]+m[:,12+r] for r in range(4)],1); c=np.stack([m[:,12+r] for r in range(4)],1)
        sg3=np.stack([m3[:,1]+m3[:,5],m3[:,2]+m3[:,6],m3[:,3]+m3[:,7]],1); ss3=sg3@np.array([1,6,36]); t3=m3[:,4:8]; m2,i2=M.ot[2]; two={int(q[1]+6*q[2]+36*q[3]):j for q,j in zip(m2.astype(int),i2)}
        for g in np.unique(ss):
            j=np.nonzero(ss==g)[0]; j3=np.nonzero(ss3==g)[0]; k=np.unique(cd(t[j])); A,B=np.searchsorted(k,cd(t[j])),np.searchsorted(k,cd(u[j])); A3=np.searchsorted(k,cd(t3[j3])); rg=reg[j[0]]
            s.blk.append(((int(g),-1),k,A,B,np.ones(len(j)),i[j],A3,np.ones(len(j3)),i3[j3],two[int(g)],1.))
            for r in range(4):
                if rg[r]: ok=c[j,r]>0; o3=t3[j3,r]>0; s.blk.append(((int(g),r),k,A[ok],B[ok],c[j[ok],r].astype(float),i[j][ok],A3[o3],t3[j3[o3],r].astype(float),i3[j3][o3],two[int(g)],float(rg[r])))
        W=np.ones(len(m)); 
        for h in range(8): W*=np.array([comb(int(a+b),int(b)) for a,b in zip(m[:,h],m[:,8+h])],float)
        t33={tuple(q[:8]):j for q,j in zip(m3,i3)}; s.dW=W; s.di=i; s.d3=np.array([t33[tuple(q[:8]+q[8:])] for q in m]); s.deq=np.array([any(all((q[k]==0) or ((k>>3&1)==(k>>b&1)) for k in range(1,16)) for b in range(3)) for q in m])
    def row(s,b,a,k):
        name,keys,A,B,co,i,A3,c3,i3,i2,cnt=b; N=s.M.N; return np.bincount(i,co*a[A]*a[B],N)-(2*k+1)*np.bincount(i3,c3*a[A3],N)+k*(k+1)*cnt*np.eye(1,N,i2)[0]
    def cuts(s,T,tol=1e-3,per=6):
        """tol: violation relative to the number of (e1,e2[,x])"""
        out=[]; best=0
        for b in s.blk:
            name,keys,A,B,co,i,A3,c3,i3,i2,cnt=b; tot=cnt*T[i2]
            if tot<.5: continue
            n=len(keys); X=np.bincount(A*n+B,co*T[i],n*n).reshape(n,n)/tot; X=(X+X.T)/2; m1=np.bincount(A3,c3*T[i3],n)/tot; ok=np.nonzero(m1>1e-6)[0]
            if not len(ok): continue
            X=X[np.ix_(ok,ok)]; m1=m1[ok]; d=np.diag(X)
            def val(mu,sq): k=np.floor(mu); return sq-(2*k+1)*mu+k*(k+1)
            found={}
            def climb(a):
                mu=a@m1; Xa=X@a; sq=a@Xa; cur=val(mu,sq)
                for _ in range(40):
                    P=val(mu+m1,sq+2*Xa+d); Q=val(mu-m1,sq-2*Xa+d); p,q=int(P.argmin()),int(Q.argmin()); st=(P[p],p,1) if P[p]<=Q[q] else (Q[q],q,-1)
                    if st[0]>=cur-1e-9: break
                    cur,p,e=st; a[p]+=e; mu+=e*m1[p]; sq+=2*e*Xa[p]+d[p]; Xa=Xa+e*X[:,p]
                if cur<-tol: found[tuple(int(q) for q in a)]=(cur,int(np.floor(mu)))
            n1=len(ok); climb(np.zeros(n1)); climb(np.ones(n1))
            for p in np.argsort(val(m1,d))[:25]: a=np.zeros(n1); a[p]=1; climb(a); 
            for p in np.argsort(val(1*0+m1.sum()-m1,(X.sum()-2*X.sum(1)+d)))[:10]: a=np.ones(n1); a[p]=0; climb(a)
            for a,(cur,k) in sorted(found.items(),key=lambda q:q[1][0])[:per]:
                full=np.zeros(n); full[ok]=a; out.append((s.row(b,full,k),("int",)+name,(full.astype(int),k))); best=min(best,cur)
        g=s.dW*T[s.d3]-T[s.di]; g[s.deq]=0; sc=T[s.d3]+1e-9; j=np.argsort(g/sc)[:60]; j=j[g[j]<-1e-4*sc[j]]
        for q in np.unique(np.c_[s.di[j],s.d3[j]],axis=0) if len(j) else []:
            p=[z for z in j if s.di[z]==q[0] and s.d3[z]==q[1]][0]; r=np.zeros(s.M.N); r[s.d3[p]]+=s.dW[p]; r[s.di[p]]-=1; out.append((r,("dist",int(p)),None))
        return out,(best,len(j))
if __name__=="__main__":
    import sys,pickle,time; from l4e import *; import gold
    E,v=gold.toft()
    for seed in (0,1,3):
        F,w=(E,v) if not seed else gold.split([tuple(sorted(e)) for e in E],v,seed); M=LP4(w,len(F)); T=gold.Tvec(M,[tuple(sorted(e)) for e in F]); P=Integ(M); c,b=P.cuts(T); rng=np.random.default_rng(seed); mn=0
        for bl in P.blk:
            for _ in range(30): a=rng.integers(-2,3,len(bl[1])).astype(float); tot=bl[10]*T[bl[9]]; mu=(np.bincount(bl[6],bl[7]*T[bl[8]],len(a))@a)/max(tot,1); mn=min(mn,P.row(bl,a,int(np.floor(mu)))@T)
        print(f"real example v={w} K={len(F)}: {len(c)} violated {b}; random integer rows min {mn:.1e}; distinctness min {(P.dW*T[P.d3]-T[P.di])[~P.deq].min()}",flush=True)
    for v,K in ((23,41),(21,41)):
        D=pickle.load(open(f"g4/p8_{v}_{K}.pkl","rb")); T=[q[1] for q in D["info"] if q[0]=="ord"]; print(v,K,"info ok",len(D["info"]))
