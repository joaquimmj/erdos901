import sys; sys.argv=['x','7']
from t import *
# (a) loc test vector entry count with and without zero entries
m=(11,1,1,1,2,1,1,0,1,1,1,1,1,0,0,0); v,s,e=23,11,2
seen=Counter()
for k in product(*(range(x+1) for x in m)):
    if sum(k)!=s or sum(k[u] for u in range(16) if u&1)!=e: continue
    if not(all(k[u]==m[u] for u in range(16) if u&8) or all(k[u]==0 for u in range(16) if u&8)): continue
    x=[0]*4;y=[0]*4
    for u in range(16):
        for c,n in ((u&1)+2,k[u]),((u&1),m[u]-k[u]):
            if u&2:x[c]+=n
            if u&4:y[c]+=n
    seen[tuple(x),tuple(y)]+=1
print('loc keys reached incl. zero entries',len(seen))
# (b) panel with h=3,4 by direct count, checker's generator
for v,K,h,s in [(9,6,3,2),(9,6,3,3),(10,5,3,4),(9,5,4,2),(9,5,4,3),(9,5,5,2)]:
    H=randH(v,K,'core' if h==4 else 'rand'); T=tables(H,v); X=ck.Ctx(v,K); M=defaultdict(int); n=0
    for fr in permutations(range(v),h):
        rest=[x for x in range(v) if x not in fr]
        for rd in combinations(rest,s):
            n+=1; rs=frozenset(rd); B=chainB(H,rs,set(rest)-rs,list(fr))-1
            if B:
                Np=Counter((len(J&rs),sum(1<<t for t,x in enumerate(fr) if x in J)) for J in H)
                for p in Np:
                    for q in Np: M[p,q]+=B*Np[p]*Np[q]
    M=clean({k:F(x,n) for k,x in M.items()})
    print('panel',v,K,h,s,M==clean(ckblock(X,T,'panel',(h,s))),len(M),flush=True)
# (c) genuine non-2-colourable covering hypergraphs
fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
H51=[frozenset(f+(7+i,12+i)) for f in fano for i in range(5)]+[frozenset((7+i if c>>i&1 else 12+i) for i in range(5)) for c in range(32) if bin(c).count('1')%2==0]
H126=[frozenset(c) for c in combinations(range(9),5)]
def twocol(H,v):
    ms=[sum(1<<x for x in e) for e in H]; full=(1<<v)-1
    return any(all(S&m and S&m!=m for m in ms) for S in range(1<<(v-1)))
def covering(H,v): return all(any(x in e and y in e for e in H) for x,y in combinations(range(v),2))
def randcover(v,K):
    while 1:
        H=[]; 
        while not covering(H,v):
            x,y=rnd.choice([p for p in combinations(range(v),2) if not any(set(p)<=e for e in H)])
            e=frozenset([x,y]+rnd.sample([z for z in range(v) if z not in(x,y)],3)); H.append(e) if e not in H else 0
        if len(H)<=K:
            while len(H)<K:
                e=frozenset(rnd.sample(range(v),5)); H.append(e) if e not in H else 0
            return H
for name,H,v,nonc in [('K51',H51,17,1),('K126',H126,9,1)]+[('cover42 v=%d'%v,randcover(v,42),v,0) for v in (10,12,14,16,18)]:
    K=len(H); assert len(set(H))==K and covering(H,v)
    if nonc: print(name,'2-colourable?',twocol(H,v),'covering',covering(H,v))
    bad=Counter(); tight=Counter(); N=0; mxr=0
    for it in range(4000):
        h=rnd.randint(1,3); s=rnd.randint(1,v-h-1); b=v-h-s; p=rnd.sample(range(v),h+s); fr=p[:h]; rd=set(p[h:]); fs=set(fr); Xc=[0]*(2<<h)
        for e in H:
            o=e-fs; U=sum(1<<t for t,x in enumerate(fr) if x in e)
            if o<=rd: Xc[U]+=1
            elif not o&rd: Xc[(1<<h)+U]+=1
        N+=1
        if nonc:
            for A in range(1<<h):
                if not any((U&~A==0 and Xc[U]) or (U&A==0 and Xc[(1<<h)+U]) for U in range(1<<h)): bad['i']+=1
        if sum(Xc)>K-(-(-s*b//6)): bad['ii']+=1
        pc=lambda z:bin(z).count('1')
        for A in range(1<<h):
            for B in range(1<<h):
                if A&B: continue
                l=sum((6-(5-pc(U)+pc(U&A))*pc(U&B))*Xc[U]+(6-pc(U&A)*(5-pc(U)+pc(U&B)))*Xc[(1<<h)+U] for U in range(1<<h)); r=6*K-(s+pc(A))*(b+pc(B))
                if l>r: bad['iii']+=1
                tight[r-l]+=1
                # direct: sum over relevant edges
                R2=rd|{x for t,x in enumerate(fr) if A>>t&1}; B2=(set(range(v))-rd-fs)|{x for t,x in enumerate(fr) if B>>t&1}
                d=0
                for e in H:
                    o=e-fs
                    if o<=rd or not o&rd: d+=6-len(e&R2)*len(e&B2)
                assert d==l
                assert sum(len(e&R2)*len(e&B2) for e in H)>=len(R2)*len(B2)
    print(name,'samples',N,'violations',dict(bad),'min slack (iii)',min(tight))
# order lemma and chain lemma on non-2-colourable ones
for name,H,v in [('K51',H51,17),('K126',H126,9)]:
    mn=99; mo=99
    for it in range(1500 if v==17 else 150):
        p=rnd.sample(range(v),v); i=rnd.randint(0,v); j=rnd.randint(i,v)
        mn=min(mn,chainB(H,set(p[:i]),set(p[j:]),p[i:j]))
    print(name,'chain min',mn)
# G-invariance of (iii) family, all h
for h in (1,2,3):
    def fam(s,b,K=42):
        out=set()
        for A in range(1<<h):
            for B in range(1<<h):
                if not A&B: out.add((tuple([6-(5-pc(U)+pc(U&A))*pc(U&B) for U in range(1<<h)]+[6-pc(U&A)*(5-pc(U)+pc(U&B)) for U in range(1<<h)]),6*K-(s+pc(A))*(b+pc(B))))
        return out
    ok=[]
    for s,b in [(10,10),(9,10)]:
        L=fam(s,b)
        for g in ck.cov_group(h,s==b): ok.append({(tuple(w[g[c]] for c in range(2<<h)),r) for w,r in L}==L)
    print('G-invariant',h,len(L),all(ok))
