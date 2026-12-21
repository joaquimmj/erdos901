import sys; sys.path.insert(0,"../refute41")
from common import *; from path2 import Path2; from math import comb,factorial; import time
def rhs(E,v,L,rank,step,cell1,ch,cap2,stat=None):
    """right side for every arrangement.  L[n,pos]=vertex; rank[pos]: -1 permanently red, k = step of the word, 99 blue; cell1[pos] bool; ch {(F,h):digit}"""
    n=len(L); rk=np.empty((n,v),int); np.put_along_axis(rk,L,np.broadcast_to(rank,(n,v)),1); c1=np.empty((n,v),bool); np.put_along_axis(c1,L,np.broadcast_to(cell1,(n,v)),1)
    nred=(rank==-1).sum(); out=np.zeros(n); RK=[rk[:,list(e)] for e in E]
    for B in E:
        r=rk[:,list(B)]; out+=(r==-1).all(1); out+=(r==99).all(1); act=~(r==-1).any(1)&(r!=99).any(1)
        N={}                                                          # number of blockers of x in B
        for x in B:
            c=np.zeros(n,int)
            for A in E:
                if set(A)&set(B)=={x}: c+=rk[:,[y for y in A if y!=x]].max(1)<rk[:,x]
            N[x]=c
        fr=(r!=-1)&(r!=99); pat=(np.where(fr,1<<np.clip(r,0,20),0)).sum(1); h=((r==99)&c1[:,list(B)]).sum(1); sr=np.argsort(r,1); NB=np.stack([N[x] for x in B],1)
        for pm,hh in set(zip(pat[act].tolist(),h[act].tolist())):
            w=np.nonzero(act&(pat==pm)&(h==hh))[0]; F=tuple(k for k in range(20) if pm>>k&1); f=len(F); d=ch[F,hh]; Ns=np.take_along_axis(NB[w],sr[w],1)       # columns = vertices of B by time
            if d<f: p=nred+F[d]-d; cap=max(1,min(comb(p,4),cap2)); x=Ns[:,d]; out[w]+=x-x*(x-1)/cap; s=(0,(x>1).sum())
            elif d<f+f*(f-1)//2: a,b=list(itertools.combinations(range(f),2))[d-f]; z=Ns[:,a]*Ns[:,b]; out[w]+=z; s=(1,(z>0).sum())
            else: out[w]+=1; s=(2,len(w))
            if stat is not None: stat[s[0]]+=int(s[1])
    return out
def pats(n): return [(F,h) for f in range(1,min(5,n)+1) for F in itertools.combinations(range(n),f) for h in range(6-f)]
def randpar(D,rng):
    while 1:
        b=[rng.randrange(0,D[0]+1),rng.randrange(0,D[1]+1)]; w=[]; z=list(b)
        for _ in range(rng.randrange(1,8)):
            q=[c for c in (0,1) if z[c]<D[c]]
            if q: c=rng.choice(q); w.append(c); z[c]+=1
        if w and 3<=sum(b)<=6: return tuple(b),tuple(w)
def frame(D,b,w):
    v=sum(D); rank=np.full(v,99); z=[0,D[0]]
    for c in (0,1): rank[z[c]:z[c]+b[c]]=-1
    z=[b[0],D[0]+b[1]]
    for k,c in enumerate(w): rank[z[c]]=k; z[c]+=1
    return rank,np.arange(v)>=D[0]
if __name__=="__main__":
    rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 11)
    for v,K,seed,cl,nE,reps in ((9,10,1,0,1,25),(10,10,2,1,1,15),(11,10,3,1,1,5),(9,10,5,1,0,4)):
        t0=time.time(); E=rnd(v,K,seed,cl); M=model(v,K); T=tvec(M,E); P=Path2(M); st=[0,0,0]; g=0; D=(v-5,5) if nE else (v,0)
        for _ in range(reps):
            b,w=randpar(D,rng); ch={p:rng.randrange(0,len(p[0])*(len(p[0])+1)//2+1) for p in pats(len(w))}; st_="".join("%x"%ch[p] for p in pats(len(w))); rank,c1=frame(D,b,w); tot=0
            for e in (E if nE else [None]):
                if nE: p0=np.array(list(itertools.permutations([x for x in range(v) if x not in e]))); p1=np.array(list(itertools.permutations(e))); L=np.hstack([np.repeat(p0,len(p1),0),np.tile(p1,(len(p0),1))])
                else: L=np.array(list(itertools.permutations(range(v))))
                tot+=rhs(E,v,L,rank,w,c1,ch,K-M.dmin,st).mean()-1
            r=P.row(nE,b,w,st_)@T; g=max(g,abs(r-tot))
        print(f"v={v} K={K} nE={nE}: {reps} random (b,word,choice), gap {g:.1e}, hits N_x>=2 / N_xN_y>0 / const {st} [{time.time()-t0:.0f}s]",flush=True); assert g<1e-9
