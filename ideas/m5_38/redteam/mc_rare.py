import sys, json, time, random
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from hyper import *

part,parts,NS=map(int,sys.argv[1:4]); v=16; K=4; g=np.random.default_rng(part); G=100; sp=C.Space(v,K)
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
quads={}
for m in sp.ext((v-5,5),3):                             # e0=1,f=2,e1=4,e2=8
    if m[6]==1==m[10] and m[7]==m[11]==m[14]==m[15]==0:
        j,i,i2,z=m[3],m[5]+m[13],m[9]+m[13],m[12]; q=quads.setdefault((j,i,i2,z),[]); q.append(m)
cases=sorted(quads.items()); print('combinations (j,i,i2,z):',len(cases)) if part==0 else 0
# 3-edge configurations for j=4 (one free vertex): added as (4,i,-,-)
for i in range(5):
    q=[m for m in sp.ext((v-5,5),2) if m[3]==4 and m[7]==0 and m[6]==1 and m[5]==i]
    if q: cases.append(((4,i,-1,-1),q))
rng=random.Random(9); res=[]; lo={}
for key,ms in cases[part::parts]:
    m=rng.choice(ms); vs=iter(range(v)); S=[set() for _ in range(4)]
    for s,n in enumerate(m):
        for _ in range(n):
            x=next(vs)
            for q in range(4):
                if s>>q&1: S[q].add(x)
    E=sorted({tuple(sorted(e)) for e in S if e}); K=len(E); sp2=sp if K==4 else C.space(v,K); T=T_vec(E,sp2.orbit,sp2.size,v); Ea=np.array(E); S=[set(e) for e in E]
    cv=np.array([[min(a&b) if len(a&b)==1 else -1 for b in S] for a in S])
    for k in range(1,5):
        mm=sample(k,G,NS)*K; Z=['0']*G
        for name,kd,uv,q in (('1','1',0,1),('2','2',0,2),('V','0',1,3)):
            o=dict(k=k,G=G,y='1',useV=[uv]*G,LX=Z,LY=Z,L1=[Z]*5,L2=[Z]*4,kind=[[kd*(G-a) for a in range(G)] for _ in range(4)])
            b=sum(x*T[t] for t,x in sp2.order_row(o).items())/C.UNIT+K; tr=mm[q].sum(); sig=(max(tr,1e-9)*K/NS)**.5*1.5
            if tr>20*K/NS: res.append((tr/b,(tr-b)/sig,name,k,key)); 
            assert tr-b<4.5*sig+1e-9,(name,k,key,tr,b,sig)
for name in '12V':
    r=[x for x in res if x[2]==name]; print(part,'kind',name,'cases',len(r),'ratio true/bound: min %.3f median %.3f max %.3f'%(min(r)[0],sorted(r)[len(r)//2][0],max(r)[0]),'largest excess in sigmas %.1f'%max(x[1] for x in r),flush=True)
