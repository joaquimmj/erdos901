# all base rows evaluated by brute force AND by gen4 on genuine covering non-2-colourable hypergraphs: they must be >= 0
import sys; from brute import *
def s4511():
    inf=11; inv=lambda x: inf if x==0 else (0 if x==inf else (-pow(x,9,11))%11)      # x -> -1/x
    sh=lambda x: x if x==inf else (x+1)%11; mu=lambda x: x if x==inf else 3*x%11
    B={frozenset([inf,1,3,4,5,9])}; todo=list(B)
    while todo:
        b=todo.pop()
        for g in (inv,sh,mu):
            c=frozenset(map(g,b))
            if c not in B: B.add(c); todo.append(c)
    assert len(B)==132; return [tuple(sorted(b-{inf})) for b in B if inf in b],11
def toft():
    F=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]; E=[tuple(f)+(7+i,12+i) for f in F for i in range(5)]
    return E+[tuple((7 if s>>i&1 else 12)+i for i in range(5)) for s in range(32) if bin(s).count("1")%2],17
def fmin(E,v):
    S=np.arange(1<<v,dtype=np.int64); f=np.zeros(1<<v,int)
    for e in E: m=sum(1<<x for x in e); f+=((S&m)==m).astype(int)+((S&m)==0)
    return f.min()
def cover(E,v):   # add edges until every pair is covered and degrees are >= dmin
    E=set(tuple(sorted(e)) for e in E); rng=random.Random(5)
    while True:
        un=[p for p in itertools.combinations(range(v),2) if not any(p[0] in e and p[1] in e for e in E)]
        if not un: return sorted(E)
        p=rng.choice(un); E.add(tuple(sorted(p+tuple(rng.sample([x for x in range(v) if x not in p],3)))))
which=sys.argv[1]
if which=="s": E,v=s4511()
elif which=="k": E,v=list(itertools.combinations(range(9),5)),9
elif which=="t": E,v=toft(); E=cover(E,v)
elif which=="tp": E,v=toft(); v=19; E=cover(E,v)
dmin=-(-(v-1)//4); E=[tuple(sorted(e)) for e in E]
print(which,"v",v,"K",len(E),"min f",fmin(E,v),"min deg",min(sum(x in e for e in E) for x in range(v)),"dmin",dmin)
assert fmin(E,v)>=1
w=int(sys.argv[2]); cap=int(sys.argv[3])
if cap: compare(which,E,v,w,dmin,cap)
else:
    ty,R,tags,T=load(E,v,w,dmin,"tmp_"+which); X=(R@T)/(1+np.abs(R*T).max(1)); i=int(X.argmin()); print("rows",len(X),"min (scaled)",X[i],tags[i],"negative beyond 1e-10:",int((X<-1e-10).sum()))
