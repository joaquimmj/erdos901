import sys, json, time, random
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from hyper import *
v,K,seed,NS=map(int,sys.argv[1:5]); rng=random.Random(seed); g=np.random.default_rng(seed)
G=100
if v==21:                                              # PG(2,4) from the difference set {0,1,6,8,18} mod 21
    E=sorted(tuple(sorted((d+x)%21 for d in (0,1,6,8,18))) for x in range(21))
else:                                                  # AG(2,5)
    E=sorted([tuple(sorted(5*x+(a*x+b)%5 for x in range(5))) for a in range(5) for b in range(5)]+[tuple(range(5*x,5*x+5)) for x in range(5)])
K=len(E); assert all(sum(p in e and q in e for e in E)==1 for p in range(v) for q in range(p))
sp=C.Space(v,K); T=T_vec(E,sp.orbit,sp.size,v); Ea=np.array(E); S=[set(e) for e in E]
inter=np.array([[len(a&b) for b in S] for a in S]); cv=np.array([[min(a&b) if len(a&b)==1 else -1 for b in S] for a in S])
def sample(k,G,NS):
    """per cell means of: F0 = sum over f, (y1,y2) of 1; F1 = y1 forced; F2 = both forced; V ; star = exists f of (*) with t* in the cell"""
    out=np.zeros((5,G)); sq=np.zeros((5,G)); n=0
    while n<NS:
        N=2000; t=g.random((N,v)); inP=np.zeros((N,v),bool); 
        if k:
            e0=g.integers(K,size=N); perm=np.argsort(g.random((N,5)),1); W=np.take_along_axis(Ea[e0],perm,1); r=np.arange(N)[:,None]
            inP[r,W[:,:k]]=True; free=np.ones((N,v),bool); free[r,W]=False
            t[r,W[:,:k]]-=1; t[r,W[:,k:]]+=1
        else: free=np.ones((N,v),bool)
        te=t[:,Ea]; last=np.take_along_axis(np.broadcast_to(Ea,(N,)+Ea.shape),te.argmax(2)[:,:,None],2)[:,:,0]
        o=te.argsort(2); y1=np.take_along_axis(np.broadcast_to(Ea,(N,)+Ea.shape),o[:,:,:1],2)[:,:,0]; y2=np.take_along_axis(np.broadcast_to(Ea,(N,)+Ea.shape),o[:,:,1:2],2)[:,:,0]
        av=~inP[:,Ea].any(2)                           # f avoids P
        nfree=free[:,Ea].sum(2); av&=nfree>0
        Fy=lambda y:((last[:,:,None]==cv[None])&(cv[None]==y[:,None,:])&(cv[None]>=0)).any(1)   # N x f
        f1=Fy(y1); f2=Fy(y2); one=nfree==1
        ty=np.take_along_axis(t,y1,1); cell=np.clip((ty*G).astype(int),0,G-1)
        def per(w): 
            z=np.zeros((N,G)); np.add.at(z,(np.repeat(np.arange(N),K),cell.ravel()),w.ravel().astype(float)); return z
        # star: every y of f forced
        cnt=np.zeros((N,K),int)
        lastcv=(last[:,:,None]==cv[None])&(cv[None]>=0)
        for q in range(5): cnt+=(lastcv&(cv[None]==Ea[:,q][None,None,:])).any(1)
        star=(cnt==5)&av; first=np.where(star,ty,9).min(1)  # choose any rule: smallest t*
        zs=np.zeros((N,G)); ii=np.nonzero(star.any(1))[0]; zs[ii,np.clip((first[ii]*G).astype(int),0,G-1)]=1
        isl=np.zeros((N,v),bool); isl[np.arange(N)[:,None],last]=True; isf=np.zeros((N,v),bool); ni=np.nonzero(av); isf[ni[0],y1[ni]]=True
        x=np.nonzero(isl&isf&free); zv=np.zeros((N,G)); np.add.at(zv,(x[0],np.clip((t[x]*G).astype(int),0,G-1)),1.)
        # kind 1 and 2 for j=4 use y1 only
        for q,z in enumerate((per(av),per(av&f1),per(av&f1&(f2|one)),zv,zs)): out[q]+=z.sum(0); sq[q]+=0
        n+=N
        sample.tot=getattr(sample,'tot',[]) 
    return out/n
def nums(x): return ['%.6f'%q for q in x]
for k in range(5):
    t0=time.time(); m=sample(k,G,NS)*(K if k else 1); den=K if k else 1
    # tangent points tuned to the densities of H: L ~ mean of sum lambda n
    tt=(np.arange(G)+1)/G; dg=5*K/v
    lam=lambda t:-np.log1p(-np.minimum(t,.999)**4)
    best={}
    lamp=lambda t,e:-np.log1p(-np.minimum(t,.9999)**e)
    for name,kd,uv,truth in (('kind0','0',0,m[0]),('kind1','1',0,m[1]),('kind2','2',0,m[2]),('V',None,1,m[3])):
        val=1e99
        for sc in (0,1,2):                             # the exact count: n edges at y, each with p = t^4 (k=0) or t^3 (k>0)
            nn,e=((4 if v==21 else 5),4) if k==0 else (k+(sc-1)*.5 if sc else k*.8,3)
            L=nums(np.minimum(nn*lamp(tt,e),6)); d=nn+1 if k==0 else nn
            LY=nums(np.minimum((nn+1)*lamp(1-np.arange(G)/G,4) if k==0 else (5-k)*lamp(1-np.arange(G)/G,3),6))
            o=dict(k=k,G=G,y='1',useV=[uv]*G,LX=L,LY=LY,L1=[L]*5,L2=[L]*4,kind=[[(kd or '0')*(G-a) for a in range(G)] for _ in range(4)])
            r=sp.order_row(o); val=min(val,sum(q*T[x] for x,q in r.items())/C.UNIT+den)
        best[name]=(val,truth.sum(),truth.sum()/val)
    print('k=%d'%k,' '.join('%s bound %.4f true %.4f ratio %.3f;'%((n,)+x) for n,x in best.items()),'star %.4f'%(m[4].sum()/den),'%.0fs'%(time.time()-t0),flush=True)
