# EQ[sigma], T <= K^d, T[ONE]=K, S4 invariance and the acceptance bound c.T <= c[ONE]K + sum max(c,0)K^d, in integers, on concrete hypergraphs
import sys; sys.argv=["x","none","1","0"]
src=open("real.py").read().split("which=sys.argv[1]")[0]; exec(src)
def dec(x,v):
    m=[0]*16
    for k in range(1,16): m[k]=x%6; x//=6
    m[0]=v-sum(m); return tuple(m)
PM=[[sum(((k>>j)&1)<<p[j] for j in range(4)) for k in range(16)] for p in itertools.permutations(range(4))]
def perm(m,P):
    u=[0]*16
    for k in range(16): u[P[k]]=m[k]
    return tuple(u)
rng=random.Random(9)
for name,(E,v) in dict(S4511=s4511(),toft=toft(),rnd22=(rng.sample(list(itertools.combinations(range(22),5)),30),22),four_disjoint=([tuple(range(5*i,5*i+5)) for i in range(4)]+[tuple(range(i,20,4)) for i in range(4)]+[(20,0,1,5,6)],21)).items():
    E=[tuple(sorted(e)) for e in E]; K=len(E); T={dec(x,v):y for x,y in Tcount(E,v).items()}; assert sum(T.values())==K**4 and min(min(m) for m in T)>=0
    for m,y in T.items():
        assert all(T.get(perm(m,P))==y for P in PM); d=len({tuple(k for k in range(1,16) if m[k] and k>>j&1) for j in range(4)}); assert y<=K**d
    S3=Counter()
    for m,y in T.items(): S3[tuple(m[k]+m[k+8] for k in range(8))]+=y
    for s,y in S3.items():
        u=[0]*16
        for k in range(8): u[k|(8 if k&4 else 0)]=s[k]
        assert y==K*T[tuple(u)]
    one=(v-5,)+(0,)*14+(5,); assert T[one]==K
    print(name,"v",v,"K",K,"ordered 4-types seen",len(T),"3-types",len(S3),"all equalities and bounds hold",flush=True)
