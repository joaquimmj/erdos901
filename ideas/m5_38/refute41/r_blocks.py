import sys; sys.path.insert(0,"../refute41")
from common import *; from blocks3 import Blocks3,mat,kern; import time
from collections import defaultdict
memo={}
def kb(n,d,x,y,t):
    """average over 2n distinct ordered points of prod (J(u)-J(w))(L(u)-L(w)), divided by 2^n"""
    if (n,d,x,y,t) not in memo:
        J=np.zeros(d); J[:x]=1; L=np.zeros(d); L[x-t:x-t+y]=1; U=np.array(list(itertools.permutations(range(d),2*n)),int).reshape(-1,2*n)
        memo[n,d,x,y,t]=np.prod((J[U[:,::2]]-J[U[:,1::2]])*(L[U[:,::2]]-L[U[:,1::2]]),1).mean()/2**n
    return memo[n,d,x,y,t]
def cmpm(b,T,Y,ky=None):
    k=b[1].tolist(); Z=mat(b,T); X=np.array([[Y.get((p,q),0.) for q in k] for p in k]); s=set(k); lost=max([abs(z) for (p,q),z in Y.items() if p not in s or q not in s] or [0]); return max(np.abs(X-Z).max(),lost),np.abs(X).max()
def g1(P,E,v,T):
    m=[set(e) for e in E]; g=big=0; nz=0
    for b in P.blk:
        if b[0][0]!="G1": continue
        _,d,n=b[0]; Y=defaultdict(float)
        for e in m:
            for f in m:
                if len(e&f)!=d[3]: continue
                c=[set(range(v))-e-f,e-f,f-e,e&f]
                for J in m:
                    for L in m:
                        z=1.
                        for r in range(4):
                            if n[r]: z*=kb(n[r],d[r],len(J&c[r]),len(L&c[r]),len(J&L&c[r]))
                        if z: Y[sum(len(J&c[r])*6**r for r in range(4)),sum(len(L&c[r])*6**r for r in range(4))]+=z
        a,x=cmpm(b,T,Y); g=max(g,a); big=max(big,x); nz+=x>1e-9
    return g,big,nz
def g2(P,E,v,T,dm):
    m=msk(E); K=len(E); g=big=0; nz=0; B={b[0]:b for b in P.blk}
    for s in sorted({b[0][1] for b in P.blk if b[0][0]=="G2"}):
        S=msk(list(itertools.combinations(range(v),s))); full=(1<<v)-1
        for mark in range(3):
            Sx,x=(S,None) if mark==0 else [(S[a],b) for a,b in [np.nonzero(((S[:,None]>>np.arange(v))&1)==(mark==2))]][0]; n=len(Sx)       # (S,x) equally likely
            ex=np.stack([np.zeros(n,int) if x is None else (e>>x)&1 for e in m],1); a=np.stack([pc(e&Sx) for e in m],1).astype(int); p=2*a+ex; w=(((a==0)|(a==5)).sum(1)-1) if x is None else ex.sum(1)-dm
            np_=np.zeros((n,12)); 
            for j in range(K): np_[np.arange(n),p[:,j]]+=1
            for cell in range(3):
                if cell:
                    c=Sx if cell==1 else full&~Sx; c=c if x is None else c&~(1<<x); Q=np.zeros((n,12,v)); sz=np.maximum(pc(c),1).astype(int); inc=((c[:,None]>>np.arange(v))&1)
                    for j in range(K): Q[np.arange(n),p[:,j]]+=(((m[j]>>np.arange(v))&1)*inc-inc*(pc(m[j]&c)/sz)[:,None])
                    f0=(Q[:,:,None,:]*np_[:,None,:,None]).reshape(n,144,v)
                else:
                    Q=np_[:,:,None]; f0=np.zeros((n,144,1))
                    for i in range(12):
                        for j in range(i,12): f0[:,12*i+j,0]=np_[:,i]*np_[:,j]*(1+(i<j))
                for wt,f,ww in ((0,f0,np.ones(n)),(1,Q,w)):
                    y=f.transpose(0,2,1).reshape(-1,f.shape[1]); X=(y*np.repeat(ww,f.shape[2])[:,None]).T@y/n; nm=("G2",s,mark,wt,cell)
                    if nm not in B: assert np.abs(X).max()<1e-9; continue
                    a_,x_=cmpm(B[nm],T,{(i,j):X[i,j] for i,j in np.argwhere(np.abs(X)>1e-13).tolist()}); g=max(g,a_); big=max(big,x_); nz+=x_>1e-9
    return g,big,nz
def g3(P,E,v,T):
    m=[frozenset(e) for e in E]; N={(e,x):sum(f&e=={x} for f in m) for e in m for x in e}; g=big=0; nz=0; V=frozenset(range(v))
    for b in P.blk:
        if b[0][0]!="G3": continue
        R=b[0][1]; Y=defaultdict(float)
        for e in m:
            for x in e:
                c0,c1=e-{x},V-e; 
                for J in m:
                    for L in m:
                        z=N[e,x]-1.
                        if R[0]: z*=len(J&L&c0)-len(J&c0)*len(L&c0)/4
                        if R[1]: z*=len(J&L&c1)-len(J&c1)*len(L&c1)/(v-5)
                        if z: Y[5*(x in J)+len(J&c0),5*(x in L)+len(L&c0)]+=z
        a,x_=cmpm(b,T,Y); g=max(g,a); big=max(big,x_); nz+=1
    D=dict.fromkeys(P.rows,0)
    for e in m:
        for f in m:
            i=len(e&f)
            for x in e:
                r=3 if x in f else 1; D["sq",i,r]+=(N[e,x]-1)*(N[e,x]-2)
                for y in e:
                    r2=3 if y in f else 1
                    if x!=y and r<=r2: D["prod",i,r,r2]+=(N[e,x]-1)*(N[e,y]-1)
            for h in m:
                q=[0]*8
                for y in V: q[(y in e)+2*(y in f)+4*(y in h)]+=1
                if q[2]<q[4]: continue
                for x in e: D["tri",tuple(q),1+2*(x in f)+4*(x in h)]+=N[e,x]-1
    gr=max(abs(P.row(*p)@T-z) for p,z in D.items()); return max(g,gr),big,nz,sum(z!=0 for z in D.values())
if __name__=="__main__":
    w=0; c=0
    for n in (1,2,3):
        for d in range(2*n,10 if n<3 else 9):
            for x in range(min(d,5)+1):
                for y in range(min(d,5)+1):
                    for t in range(max(0,x+y-d),min(x,y)+1): w=max(w,abs(kb(n,d,x,y,t)-kern(n,d,x,y,t))); c+=1
    print(f"K_n against point enumeration: {c} cases, gap {w:.1e}",flush=True)
    for v,K,seed,cl in ((9,10,1,0),(10,10,2,1),(11,10,3,1),(12,10,4,0)):
        t0=time.time(); E=rnd(v,K,seed,cl); M=model(v,K); T=tvec(M,E); M.fn_=M.fn; P=Blocks3(M); a=g1(P,E,v,T); c=g3(P,E,v,T); b=g2(P,E,v,T,M.dmin) if v<12 else None
        print(f"v={v} K={K}: (gap, largest, nonzero matrices) G1 {a} G2 {b} G3 {c} [{time.time()-t0:.0f}s]",flush=True)
