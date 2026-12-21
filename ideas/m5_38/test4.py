# brute-force test of gen4 (n=3, v=7): row.T(H) = sum over fixed edges of the average over placements of the product; Fano satisfies every row
import itertools, random, subprocess, numpy as np
np.seterr(all="ignore"); n,v,K,dmin=3,7,7,3; P4=list(itertools.permutations(range(4)))
def canon(m):
    b=None
    for p in P4:
        q=[0]*16
        for k in range(16): q[sum(1<<p[j] for j in range(4) if k>>j&1)]=m[k]
        b=tuple(q) if b is None or tuple(q)<b else b
    return b
memo={}
def Tvec(H,ty):
    ix={t:i for i,t in enumerate(ty)}; T=np.zeros(len(ty)); c={}
    for tr in itertools.product(H,repeat=4):
        m=[0]*16
        for y in range(v): m[sum((y in tr[j])<<j for j in range(4))]+=1
        c[tuple(m)]=c.get(tuple(m),0)+1
    for m,x in c.items():
        if m not in memo: memo[m]=canon(m)
        T[ix[memo[m]]]=x
    return T
def parse(tag):
    fam,a=tag.split(":")
    if fam=="R":
        h=a.split(" "); p=h[0].split("|"); nf,C=int(p[0]),int(p[1]); tg=[list(map(int,x.split(","))) for x in p[2:]]; F=[]
        for z in h[1:]: k,q=z.split("-"); F.append((k[:3],int(k[3:]),int(q)))
        return nf,C,tg,F
    if fam=="F": s,k,l=map(int,a.split(",")); return 0,2,[[v-s,s]],[("cut",2,q) for q in (k,k+1,l,l+1)]
    mm,b=a.split("|"); mm=list(map(int,mm.split(","))); b=list(map(int,b.split(","))); nf={2:1,4:2,8:3}[len(mm)]
    if fam[0] in "PIT": k=int(fam[1:] or 0); return nf,2,[[x-y,y] for x,y in zip(mm,b)],{"P":[("cut",2,1)],"I":[("cut",2,k),("cut",2,k+1)],"T":[("cut",2,1),("cut",2,k),("cut",2,k+1)]}[fam[0]]
    k=int(fam.lstrip("CD") or 0); C=1+len(b); tg=[[x-sum(q==s for q in b)]+[int(q==s) for q in b] for s,x in enumerate(mm)]; M=2 if len(b)==1 else 6
    return nf,C,tg,([("has",M,k),("has",M,k+1)] if k else [("has",M,dmin if len(b)==1 else 1)])
def places(els,tg):   # all ways to split els into cells of sizes tg
    if len(tg)==1: yield {e:0 for e in els}; return
    for c in itertools.combinations(els,tg[-1]):
        for r in places([e for e in els if e not in c],tg[:-1]): yield {**r,**{e:len(tg)-1 for e in c}}
def brute(H,tag):
    nf,C,tg,F=parse(tag); tot=0.
    for tr in itertools.product(H,repeat=nf):
        side=[[] for _ in range(1<<nf)]
        for y in range(v): side[sum((y in tr[j])<<j for j in range(nf))].append(y)
        if any(len(s)!=sum(t) for s,t in zip(side,tg)): continue
        z=c=0
        for pl in itertools.product(*[list(places(s,t)) for s,t in zip(side,tg)]):
            cell={}; [cell.update(p) for p in pl]; x=1
            for k,M,q in F:
                X={y for y in range(v) if M>>cell[y]&1}; x*=(sum(1 for e in H if e<=X or not e&X) if k=="cut" else sum(1 for e in H if X<=e))-q
            z+=x; c+=1
        tot+=z/c
    return tot
def load(fn,N): t=open(fn+".tag").read().split("\n")[:-1]; return t,np.fromfile(fn+".bin").reshape(len(t),N)
ty=[tuple(map(int,l.split())) for l in open("g4/t3.ty")]; N=len(ty); tags,R=load("g4/t3",N); random.seed(4)
Fano=[frozenset(e) for e in [(0,1,3),(1,2,4),(2,3,5),(3,4,6),(4,5,0),(5,6,1),(6,0,2)]]; TF=Tvec(Fano,ty); print("Fano, base rows: min",(R@TF).min())
(-3-np.random.default_rng(1).random(N)*3).tofile("g4/neg.bin"); subprocess.run("./gen4 sep 3 7 7 1 3 g4/s3 g4/neg.bin 4000 7 4000".split(),check=True); ts,RS=load("g4/s3",N); print("Fano, random rows:",len(ts),"min",(RS@TF).min())
for i in np.nonzero(RS@TF<-1e-6)[0][:5]: print("  BAD",ts[i],RS[i]@TF,brute(Fano,ts[i]))
bad=0; cnt=0; byf={}
for i,t in enumerate(tags): byf.setdefault(t.split(":")[0],[]).append(i)
for rep in range(2):
    H=[frozenset(c) for c in random.sample(list(itertools.combinations(range(v),n)),7)]; T=Tvec(H,ty)
    todo=[(tags[i],R[i]) for L in byf.values() for i in random.sample(L,min(4,len(L)))]+[(ts[i],RS[i]) for i in random.sample(range(len(ts)),90)]
    for t,r in todo:
        b=brute(H,t); cnt+=1
        if abs(b-r@T)>1e-7*(1+abs(b)): bad+=1; print("MISMATCH",t,b,r@T) if bad<6 else None
print("identity checks",cnt,"mismatches",bad)
