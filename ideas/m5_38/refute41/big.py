# v=23 K=41 random hypergraph (production type list): Monte Carlo of the definitions against the modules, z-scores; and pointwise validity on real non-2-colourable examples
import sys; sys.path.insert(0,"../refute41")
from common import *; from r_panel import Bcount; from r_path2 import rhs,pats,frame,randpar; from r_blocks import mat; from panel import Panel; from path2 import Path2; from blocks3 import Blocks3; import time
rng=np.random.default_rng(5); mode=sys.argv[1]; t0=time.time()
def perms(n,v): return np.argsort(rng.random((n,v)),1)
def zs(S,Y,what):
    S=np.array(S); mu=S.mean(0); se=S.std(0,ddof=1)/len(S)**.5; ok=se>1e-9*max(1,np.abs(Y).max()); z=(mu-Y)[ok]/se[ok]; print(f"{what}: {ok.sum()} entries, rms z {np.sqrt((z**2).mean()):.2f}, max |z| {np.abs(z).max():.1f}, deterministic entries gap {np.abs((mu-Y)[~ok]).max(initial=0):.1e}, median rel. s.e. {np.median(se[ok]/np.maximum(np.abs(Y[ok]),1e-12)):.3f} [{time.time()-t0:.0f}s]",flush=True)
if mode in("panel","path","g2"):
    v,K=23,41; E=rnd(v,K,1); M=model(v,K); T=tvec(M,E); m=msk(E); print("T of a random hypergraph on v=23, K=41: all types present in the list; orbits hit",(T>0).sum(),"of",M.N,flush=True)
if mode=="panel":
    P=Panel(M,((3,9),(4,9),(5,8)),kernels=(0,1,2)); BL={b[0]:b for b in P.blk}
    for h in (3,4,5):
        s={3:9,4:9,5:8}[h]; S=6<<h; acc=[[],[],[]]; pos=[]
        for _ in range(40):
            L=perms(2500,v); red=(1<<L[:,:s]).sum(1); F=L[:,s:s+h]; B,blue=Bcount(E,m,v,F,red); n=len(L); ky=np.stack([pc(x&red).astype(int)<<h|sum((x>>F[:,j]&1)<<j for j in range(h)) for x in m],1)
            N=np.zeros((n,S)); [np.add.at(N,(np.arange(n),ky[:,j]),1) for j in range(K)]; acc[0].append((N*B[:,None]).T@N/n); pos.append((B+1).mean())
            for k,z,sz in ((1,red,s),(2,blue,v-s-h)):
                W=np.zeros((n,S,v)); inz=(z[:,None]>>np.arange(v))&1
                for j in range(K): W[np.arange(n),ky[:,j]]+=((m[j]>>np.arange(v))&1)*inz-inz*(pc(m[j]&z)/sz)[:,None]
                y=W.transpose(0,2,1).reshape(-1,S); acc[k].append((y*np.repeat(B,v)[:,None]).T@y/n)
        for k in range(3):
            b=BL["panel",h,s,k,0]; Y=P.matrix(b,T); i=b[1]; zs([a[np.ix_(i,i)] for a in acc[k]],Y,f"panel h={h} s={s} kernel {k} (mean count {np.mean(pos):.3f})")
if mode=="path":
    P=Path2(M); r=random.Random(3); q=0; Z=[]
    while q<10:
        b,w=randpar((v-5,5),r); w=w+tuple(r.choice((0,0,0,1)) for _ in range(3))
        if b[1]+w.count(1)>5: continue
        q+=1; ch={p:r.randrange(0,len(p[0])*(len(p[0])+1)//2+1) for p in pats(len(w))}; rank,c1=frame((v-5,5),b,w); val=[]
        for e in E:
            o=np.array([x for x in range(v) if x not in e]); n=250; L=np.hstack([o[perms(n,v-5)],np.array(e)[perms(n,5)]]); x=rhs(E,v,L,rank,w,c1,ch,K-M.dmin); val.append((x.mean()-1,x.var()/n))
        val=np.array(val); y=P.row(1,b,w,"".join("%x"%ch[p] for p in pats(len(w))))@T; z=(val[:,0].sum()-y)/val[:,1].sum()**.5; Z.append(z); print(f"path2 b={b} word={''.join(map(str,w))}: MC {val[:,0].sum()/K+1:.4f} row {y/K+1:.4f} z {z:.2f} [{time.time()-t0:.0f}s]",flush=True)
if mode=="g2":
    P=Blocks3(M,("G2",),[11]); s=11; bl={b[0]:b for b in P.blk}; acc={}
    for _ in range(40):
        n=1500; L=perms(n,v); Sx=(1<<L[:,:s]).sum(1)
        for mark in range(3):
            x=None if mark==0 else L[:,s] if mark==1 else L[:,0]; ex=np.stack([np.zeros(n,int) if x is None else (e>>x)&1 for e in m],1); a=np.stack([pc(e&Sx) for e in m],1).astype(int); p=2*a+ex; w=(((a==0)|(a==5)).sum(1)-1) if x is None else ex.sum(1)-M.dmin
            N=np.zeros((n,12)); [np.add.at(N,(np.arange(n),p[:,j]),1) for j in range(K)]; acc.setdefault((mark,1,0),[]).append((N*w[:,None]).T@N/n)
            f=np.zeros((n,144))
            for i in range(12):
                for j in range(i,12): f[:,12*i+j]=N[:,i]*N[:,j]*(1+(i<j))
            acc.setdefault((mark,0,0),[]).append(f.T@f/n)
            for cell in (1,2):
                c=Sx if cell==1 else ((1<<v)-1)&~Sx; c=c if x is None else c&~(1<<x); inc=(c[:,None]>>np.arange(v))&1; sz=pc(c); Q=np.zeros((n,12,v))
                for j in range(K): Q[np.arange(n),p[:,j]]+=((m[j]>>np.arange(v))&1)*inc-inc*(pc(m[j]&c)/sz)[:,None]
                y=Q.transpose(0,2,1).reshape(-1,12); acc.setdefault((mark,1,cell),[]).append((y*np.repeat(w,v)[:,None]).T@y/n)
                if _<20: y=(Q[:200,:,None]*N[:200,None,:,None]).reshape(200,144,v).transpose(0,2,1).reshape(-1,144); acc.setdefault((mark,0,cell),[]).append(y.T@y/200)
    for q,z in sorted(acc.items()): b=bl[("G2",s)+q]; i=b[1]; zs([a[np.ix_(i,i)] for a in z],mat(b,T),f"G2 s={s} mark,weight,cell={q}")
