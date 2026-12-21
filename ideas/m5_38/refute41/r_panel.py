import sys; sys.path.insert(0,"../refute41")
from common import *; from panel import Panel; import time
from math import perm
def orders(v,h,s):
    F=np.array(list(itertools.permutations(range(v),h)),np.int64).reshape(-1 if h else 1,h); C=msk(list(itertools.combinations(range(v),s)))
    fm=(1<<F).sum(1) if h else np.zeros(1,np.int64); a,b=np.nonzero((fm[:,None]&C[None])==0); return F[a],C[b]
def pairlist(E): return [(i,j,(set(a)&set(b)).pop()) for i,a in enumerate(E) for j,b in enumerate(E) if len(set(a)&set(b))==1]
def Bcount(E,m,v,F,red):
    """literal definition"""
    n,h=F.shape; allv=(1<<v)-1; fm=(1<<F).sum(1) if h else np.zeros(n,np.int64); blue=allv&~red&~fm; B=-np.ones(n)
    for x in m: B+=(x&~red)==0; B+=(x&~blue)==0
    pre=[red.copy()]; 
    for j in range(h): pre.append(pre[-1]|1<<F[:,j])                 # pre[j]=red+free earlier than step j
    P=pairlist(E)
    for g,k,x in P:
        for j in range(h):
            at=F[:,j]==x; late=allv&~pre[j]&~(1<<x)                   # blue or later free
            B+=at&(((m[g]&~(1<<x))&~pre[j])==0)&(((m[k]&~(1<<x))&~late)==0)
    return B,blue
def mats(E,v,h,s):
    F,red=orders(v,h,s); m=msk(E); n=len(F); t=v-s-h; B,blue=Bcount(E,m,v,F,red); a=[pc(x&red).astype(int) for x in m]; b=[pc(x&blue).astype(int) for x in m]
    key=[a[i]<<h|sum(((x>>F[:,j]&1)<<j for j in range(h)),np.zeros(n,np.int64)) for i,x in enumerate(m)]; S=6<<h; X=np.zeros((4,S*S))
    for i in range(len(m)):
        for j in range(len(m)):
            kr=pc(m[i]&m[j]&red)-a[i]*a[j]/max(s,1); kb=pc(m[i]&m[j]&blue)-b[i]*b[j]/max(t,1); k=key[i]*S+key[j]
            for q,w in enumerate((1.,kr,kb,kr*kb)): X[q]+=np.bincount(k,B*w,S*S)
    return X.reshape(4,S,S)/n,(B>0).sum()
if __name__=="__main__":
  for v,K,seed,cl,jobs in ((9,10,1,0,[(0,4),(1,4),(2,3),(3,3),(4,2),(5,2),(3,5),(1,None)]),(10,10,2,1,[(1,4),(2,4),(3,3),(4,3),(2,5),(5,2)]),(11,10,3,1,[(1,5),(2,4),(3,4),(4,3),(5,3)]),(11,10,4,0,[(3,4),(4,3),(1,5)])):
    t0=time.time(); E=rnd(v,K,seed,cl); M=model(v,K); T=tvec(M,E); P=Panel(M,jobs)
    for h,s in jobs:
        s=(v-h)//2 if s is None else s; X,_=mats(E,v,h,s); g=0; nb=0; big=0
        for b in P.blk:
            (_,hh,ss,k,sg),ky=b[0],b[1]
            if (hh,ss)!=(h,s): continue
            nb+=1; V=np.zeros((len(ky),6<<h))
            for r,p in enumerate(ky.tolist()):
                V[r,p]=1; mk=[p>>j&1 for j in range(h)]; q=(5-(p>>h)-sum(mk))<<h|sum(z<<(h-1-j) for j,z in enumerate(mk))
                if sg and q!=p: V[r,q]=sg
            Y=V@X[k]@V.T; Z=P.matrix(b,T); g=max(g,np.abs(Y-Z).max()); big=max(big,np.abs(Y).max())
            miss=[p for p in range(6<<h) if p not in set(ky.tolist()) and np.abs(X[k][p]).max()>1e-9] if not sg else []; assert not miss,(b[0],miss)
        print(f"v={v} K={K} h={h} s={s} t={v-h-s}: {nb} blocks gap {g:.1e} largest {big:.2f}",flush=True); assert g<1e-9
    print(f"  [{time.time()-t0:.0f}s]")
