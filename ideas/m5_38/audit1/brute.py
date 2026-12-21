# Definition-level brute force of every base row (P,I,T,F,D,DD,C,CC) of gen4 on concrete hypergraphs; T(H) counted vertex by vertex.
import sys, os, subprocess, itertools, random, numpy as np
from collections import Counter, defaultdict
W=np.array([0]+[6**k for k in range(15)],dtype=np.int64)
def Tcount(E,v):          # Counter: base-6 key of the ordered 4-type -> number of ordered 4-tuples
    K=len(E); A=np.zeros((K,v),np.int64)
    for i,e in enumerate(E): A[i,list(e)]=1
    cnt=Counter(); q=(A[None,:,:]*4+A[:,None,:]*8).reshape(-1,v)   # (e4,e3)
    for a in range(K):
        for b in range(K):
            u,c=np.unique(W[q+A[a]+2*A[b]].sum(1),return_counts=True)
            for x,y in zip(u.tolist(),c.tolist()): cnt[x]+=y
    return cnt
def load(E,v,w,dmin,fn):
    K=len(E); subprocess.run(["./gen4","base","5",str(v),str(K),str(w),str(dmin),fn],check=True,env=dict(os.environ,NT="2"),stdout=subprocess.DEVNULL)
    ty=np.loadtxt(fn+".ty",dtype=int,ndmin=2); R=np.fromfile(fn+".bin").reshape(-1,len(ty)); tags=open(fn+".tag").read().split("\n")[:-1]
    for x in (".ty",".bin",".tag",".ot"): os.remove(fn+x)
    cnt=Tcount(E,v); T=np.array([cnt.get(int((t*W).sum()),0) for t in ty],float)
    keys={int((t*W).sum()):i for i,t in enumerate(ty)}
    P=[[sum(((k>>j)&1)<<p[j] for j in range(4)) for k in range(16)] for p in itertools.permutations(range(4))]
    seen=0
    for x,y in cnt.items():      # every ordered type seen belongs to a listed orbit, with the same count
        t=[0]*16; z=x
        for k in range(1,16): t[k]=z%6; z//=6
        ok=False
        for p in P:
            u=[0]*16
            for k in range(16): u[p[k]]=t[k]
            i=keys.get(int((np.array(u)*W).sum()))
            if i is not None: ok=True; assert T[i]==y
        assert ok; seen+=y
    assert seen==K**4
    return ty,R,tags,T
def brute(E,v,tags,dmin,sel=None):
    K=len(E); ms=[sum(1<<x for x in e) for e in E]; S=np.arange(1<<v,dtype=np.int64); f=np.zeros(1<<v,np.int64)
    for m in ms: f+=((S&m)==m).astype(int)+((S&m)==0)
    pc=np.array([bin(x).count("1") for x in range(256)],np.int8); POP=lambda x: sum(pc[(x>>(8*i))&255] for i in range(4)).astype(np.int64)
    deg=[sum(x in e for e in E) for x in range(v)]; cod=[[sum(x in e and y in e for e in E) for y in range(v)] for x in range(v)]
    want=defaultdict(list)
    for i,t in enumerate(tags):
        if sel is None or i in sel:
            name,arg=t.split(":")
            if name=="F": want[0,(v,)].append((i,name,tuple(map(int,arg.split(",")))))
            else: a,b=arg.split("|"); a=tuple(map(int,a.split(","))); want[{2:1,4:2,8:3}[len(a)],a].append((i,name,tuple(map(int,b.split(",")))))
    out={}; hit=Counter()
    for (nf,m),L in want.items():
        val=defaultdict(float)
        for tup in itertools.product(range(K),repeat=nf):
            reg=[sum(((ms[e]>>x)&1)<<j for j,e in enumerate(tup)) for x in range(v)]
            if tuple(reg.count(s) for s in range(1<<nf))!=m: continue
            code=np.zeros(1<<v,np.int64); need=any(q[1][0] in "PITF" for q in L)
            if need:
                for s in range(1<<nf): code+=POP(S&sum(1<<x for x in range(v) if reg[x]==s))*32**s
                uc,inv=np.unique(code,return_inverse=True); num=np.bincount(inv); pos={int(c):j for j,c in enumerate(uc)}
                mom=[np.bincount(inv,weights=(f**p).astype(float)) for p in range(5)]
            for i,name,b in L:
                if name=="F": s,k,l=b; pol=np.poly([k,k+1,l,l+1]); c=(s,)
                elif name=="P": pol=np.poly([1]); c=b
                elif name[0]=="I": k=int(name[1:]); pol=np.poly([k,k+1]); c=b
                elif name[0]=="T": k=int(name[1:]); pol=np.poly([1,k,k+1]); c=b
                else: pol=None
                if pol is not None:
                    j=pos[sum(x*32**s for s,x in enumerate(c))]; val[i]+=sum(a*mom[p][j] for p,a in enumerate(pol[::-1]))/num[j]
                else:
                    X=[x for x in range(v) if reg[x]==b[0]]
                    if name[0]=="D": g=[(deg[x]-dmin) if name=="D" else (deg[x]-int(name[2:]))*(deg[x]-int(name[2:])-1) for x in X]
                    else:
                        g=[(cod[x][y]-1) if name=="C" else (cod[x][y]-int(name[2:]))*(cod[x][y]-int(name[2:])-1) for x in X for y in range(v) if reg[y]==b[1] and y!=x]
                    val[i]+=sum(g)/len(g)
                hit[i]+=1
        for i,_,_ in L: out[i]=val.get(i,0.)
    return out,hit
def compare(name,E,v,w,dmin,cap=None,rng=random.Random(1)):
    E=[tuple(sorted(e)) for e in E]; assert len(set(E))==len(E)
    ty,R,tags,T=load(E,v,w,dmin,f"tmp_{name}"); X=R@T; sel=None
    if cap:                      # keep at most cap rows per family, preferring rows whose fixed type occurs in H
        fam=defaultdict(list); present=set()
        ms=[set(e) for e in E]
        for nf in (1,2,3):
            for tup in itertools.product(range(len(E)),repeat=nf):
                c=Counter(sum((x in ms[e])<<j for j,e in enumerate(tup)) for x in range(v)); present.add(",".join(str(c[s]) for s in range(1<<nf)))
        for i,t in enumerate(tags):
            if t[0]=="F" or t.split(":")[1].split("|")[0] in present: fam[t.split(":")[0].rstrip("0123456789")].append(i)
        sel=set(i for L in fam.values() for i in rng.sample(L,min(cap,len(L))))
    out,hit=brute(E,v,tags,dmin,sel); st={}
    for i,b in out.items():
        fam=tags[i].split(":")[0].rstrip("0123456789"); s=st.setdefault(fam,[0,0,0.,0.]); s[0]+=1; s[1]+=hit[i]>0; s[2]=max(s[2],abs(b-X[i])/(1+np.abs(R[i]*T).sum())); s[3]=min(s[3],b)
    print(f"{name}: v={v} K={len(E)} types={len(ty)} rows={len(tags)}",{k:f"rows {a}, nonempty {b}, max rel err {c:.1e}, min {d:.2e}" for k,(a,b,c,d) in st.items()},flush=True)
    return max(s[2] for s in st.values())
if __name__=="__main__":
    rng=random.Random(int(sys.argv[3])); v,K=int(sys.argv[1]),int(sys.argv[2]); cap=int(sys.argv[4]) if len(sys.argv)>4 else None
    E=rng.sample(list(itertools.combinations(range(v),5)),K); w=int(sys.argv[5]) if len(sys.argv)>5 else v-(v+1)//2
    assert compare(f"rnd{v}_{K}_{sys.argv[3]}",E,v,w,2,cap)<1e-9; print("OK")
