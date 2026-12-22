"""cmp41.py v [norb]: ref41.py against the production code, family by family, with the actual float dual; run from m38lp.  Also defines the conversion of every pickle item to the notation of SPEC41.md."""
import sys,os,pickle,time; sys.path[:0]=['.','exact41']; import numpy as np; from collections import defaultdict; from itertools import combinations_with_replacement as cwr
from ref41 import *; import l11,l14
def orbits_mono(h,sym):
    """orbit number -> representative monomial, in the numbering of cover3.Cov"""
    G=cov_group(h,sym); rep={}
    for c in [()]+[c for r in range(1,5) for c in cwr(range(2<<h),r)]: rep.setdefault(min(tuple(sorted(g[x] for x in c)) for g in G),len(rep))
    return list(rep)
def dec(k): return tuple(int(k)//6**q%6 for q in range(4))
def main(v,norb):
    t0=time.time(); K=41; fn=next(f"g4/{p}_{v}_41.pkl" for p in ("cb","cf","ch") if os.path.exists(f"g4/{p}_{v}_41.pkl")); P=pickle.load(open(fn,"rb")); D=(l11 if "cb_" in fn else l14).Drv(v,K,1,Rmax=2); M=D.M; col=M.col; D.act=P["act"]; bl=D.blocks(D.x0); raw=D.P.blk+D.L.blk+(D.N.blk+D.G1.blk if "cb_" not in fn else [])
    ot=[(int(r),tuple(int(x) for x in m[:1<<r]),int(i)) for r in M.ot for m,i in zip(*M.ot[r])]; rng=np.random.default_rng(1); S=set(rng.choice(M.N,norb,replace=False).tolist())|{int(M.one)}; by=defaultdict(list); [by[i].append(m) for r,m,i in ot]
    # own type space: all ordered types, orbit = canonical form, must be the production one
    if v in(17,23):
        L=[(v,)]
        for _ in range(4): L=[x for m in L for x in extend(m)]
        A={m:i for r,m,i in ot if r==4}; assert set(L)==set(A); c={}; assert all(c.setdefault(canon(m),i)==i for m,i in A.items()) and len(c)==M.N; assert all(A[lift(m)]==i for r,m,i in ot); assert all(col[i]==K**distinct(m) for m,i in A.items()); print("  types",len(L),"orbits",len(c),"ok",flush=True)
    def fold(f,ix): return np.array([float(sum(f(m) for m in by[i])) for i in ix])
    al=np.arange(M.N); S=np.array(sorted(S)); gap=defaultdict(float); cnt=defaultdict(int)
    def note(k,a,b):
        s=np.abs(b).max()
        if s==0: assert np.abs(a).max()<1e-12; return
        gap[k]=max(gap[k],np.abs(a-b).max()/s); cnt[k]+=1
    # base rows (known up to a positive factor)
    tags=D.tag[P["act"]]; y,Y=P["dual"]; nb=len(tags); R=D.base[P["act"]]/col; k=0
    for kind in "PCD":
        g=[j for j in range(nb) if tags[j].startswith(kind+":")]; g=sorted(g,key=lambda j:-y[j])[:6]
        for j in g:
            a,c=[tuple(map(int,q.split(","))) for q in tags[j][2:].split("|")]; f={"P":lambda m:row_P(m,a,c),"D":lambda m:row_D(m,a,c[0],M.dmin),"C":lambda m:row_C(m,a,*c)}[kind]; z=fold(f,al); q=np.abs(z*col).max(); note("row "+kind,z*col/q,R[j]*col)
    yc=y[len(y)-len(P["cuts"]):]
    for a,q,r in sorted(zip(P["info"],yc,P["cuts"]),key=lambda z:-z[1]):
        z=None; f=a[-1]; r=r/col*f
        if a[0]=="path" and cnt["row path"]<6: i,b,w=a[2]; z=fold(lambda m: row_path(m,v,i,b,w),al)
        elif a[0]=="dist" and cnt["row dist"]<3:
            t=tuple(int(x) for x in M.ot[4][0][a[1][1]]); z=fold(lambda m: row_dist(m,t),al)
        elif a[0] in("cov","cov3") and q>1e-9:
            h,s,N=a[1]; sym=2*s+h==v; assert N==K-(-(-s*(v-h-s)//6)); rp=orbits_mono(h,sym); assert len(rp)==len(a[2]); p={len(c):[] for c in rp}; [p[len(c)].append((c,x)) for c,x in zip(rp,a[2]) if x]
            z=np.array([sum(x*float(cov_mono(m,h,s,c)) for m in by[i] for c,x in p[nedges(m)]) for i in S]); z+=(S==M.one)*sum(x for _,x in p.get(0,[]))/K; note("row "+a[0]+f" h={h}",z,r[S]); continue
        elif a[0]=="sep" and ":3|2|" in a[1]:
            c=[tuple(map(int,x.split(","))) for x in a[1].split(" ")[0].split("|")[2:]]; z=fold(lambda m: row_P(m,tuple(map(sum,c)),tuple(x[1] for x in c)),al); z=z*col/np.abs(z*col).max(); r=r*col/np.abs(r*col).max()     # stored up to a positive factor
        if z is not None: note("row "+a[0],z,r)
    print("  rows",dict(cnt),{k:float(f"{x:.1e}") for k,x in gap.items()},f"[{time.time()-t0:.0f}s]",flush=True)
    # blocks: contribution <Y,X_b> on the sampled orbits
    for (n,A,B,co,i,d),(nm,_),U,q,b in zip(bl,P["names"],P["U"],Y,raw):
        if U.shape[1]==n: U=np.eye(n)                                   # sdp2.py rotates only the blocks with a kernel
        Z=U@q@U.T/d/d[:,None]/20.; keys=b[1]; mine=np.bincount(i,co*Z[A,B],M.N)[S]/col[S]; fam="A" if nm[0]=="A" else "B%d"%nm[1] if nm[0]=="B" else nm[0] if nm[0] in("panel","G1") else "loc%d"%nm[3]
        if cnt[fam]>=(12 if fam!="panel" else 9) and rng.random()<.8: continue
        if fam=="panel" and nm[1]>3: continue
        E={}; sg=lambda k: 1
        if fam in("A","G1"): kk=[dec(k) for k in keys]
        elif fam=="B0": kk=[int(k) for k in keys]
        elif fam=="B1": kk=[(int(k)//2,int(k)%2) for k in keys]
        elif fam[:3]=="loc": kk=[dec(k)[::-1] for k in keys]
        else: kk=[(int(k)>>nm[1],int(k)&(1<<nm[1])-1) for k in keys]
        E={k:(j,1) for j,k in enumerate(kk)}
        if fam=="panel" and nm[4]:                                      # undo the reversal split: p' = (5-a-|mask|, reversed mask) gets the coordinate of p times the sign
            h=nm[1]
            for j,(a,x) in enumerate(kk):
                pr=(5-a-bin(x).count("1"),int(format(x,f"0{h}b")[::-1],2)); 
                if pr!=(a,x): E[pr]=(j,nm[4])
                elif nm[4]<0: del E[a,x]
        f={"A":lambda m:blk_A(m,nm[1],nm[2]),"B0":blk_B0,"B1":blk_B1,"G1":lambda m:blk_G1(m,nm[1],nm[2]),"panel":lambda m:blk_panel(m,v,nm[1],nm[2])}.get(fam) or (lambda m:blk_loc(m,v,nm[0],nm[1],[q for q in range(4) if nm[4]>>q&1],nm[3],nm[2]))
        z=[]
        for o in (S if fam!="panel" else S[:12]):
            x=0.
            for m in by[o]:
                for (p,r),w in f(m).items():
                    if p in E and r in E: x+=float(w)*Z[E[p][0],E[r][0]]*E[p][1]*E[r][1]
                    elif w and fam!="panel": assert 0,("dropped key with a nonzero entry",nm,p,r,w)
            z.append(x)
        note(fam,np.array(z),mine[:len(z)])
        if time.time()-t0>float(os.environ.get("TM","500")): print("  time limit"); break
    print(f"v={v} {os.path.basename(fn)} compared {dict(cnt)}\n   largest relative gap",{k:float(f"{x:.1e}") for k,x in gap.items()},f"[{time.time()-t0:.0f}s]",flush=True)
if __name__=="__main__": main(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 25)
