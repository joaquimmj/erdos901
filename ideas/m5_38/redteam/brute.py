"""Base rows by literal enumeration of the definition, own code, small random hypergraphs (repeated fixed edges, a=b, region 0, k<0 included)."""
import sys, random, itertools as it
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from hyper import *
from collections import Counter
seed=int(sys.argv[1]); rng=random.Random(seed); n=Counter()
for v,K in ((10,7),(9,12),(11,5)):
    E=[set(e) for e in rand_H(rng,v,K)]; sp=C.Space(v,K); T=T_vec([tuple(sorted(e)) for e in E],sp.orbit,sp.size,v)
    def reg(t): 
        R=[[] for _ in range(1<<len(t))]
        for x in range(v): R[sum((x in e)<<i for i,e in enumerate(t))].append(x)
        return R
    for rep in range(int(sys.argv[2])):
        for fam,nf in dict(P=3,I=2,T=1,F=0,D=3,DD=2,C=3,CC=2).items():
            k,l=rng.randint(-3,6),rng.randint(-3,6); R0=reg([rng.choice(E) for _ in range(nf)]); r=[len(x) for x in R0]
            h={'P':lambda n:n-1,'C':lambda n:n-1,'D':lambda n:n-(v+2)//4,'I':lambda n:(n-k)*(n-k-1),'DD':lambda n:(n-k)*(n-k-1),'CC':lambda n:(n-k)*(n-k-1),'T':lambda n:(n-1)*(n-k)*(n-k-1),'F':lambda n:(n-k)*(n-k-1)*(n-l)*(n-l-1)}[fam]
            if fam in 'PITF': c=[rng.randint(0,x) for x in r]
            elif fam[0]=='D': c=[rng.choice([i for i,x in enumerate(r) if x])]
            else: c=list(rng.choice([(a,b) for a in range(len(r)) for b in range(len(r)) if r[a] and r[b]-(a==b)>0]))
            tag='F:%d,%d,%d'%(c[0],k,l) if fam=='F' else '%s%s:%s|%s'%(fam,k if fam in('I','T','DD','CC') else '',','.join(map(str,r)),','.join(map(str,c)))
            tot=Fr(0)
            for t in it.product(E,repeat=nf):
                R=reg(t)
                if [len(x) for x in R]!=r: continue
                if fam in 'PITF': 
                    vals=[]
                    for ch in it.product(*(it.combinations(x,y) for x,y in zip(R,c))):
                        S=set().union(*map(set,ch)); vals.append(h(sum(e<=S or e.isdisjoint(S) for e in E)))
                elif fam[0]=='D': vals=[h(sum(x in e for e in E)) for x in R[c[0]]]
                else: vals=[h(sum(x in e and y in e for e in E)) for x in R[c[0]] for y in R[c[1]] if x!=y]
                tot+=Fr(sum(vals),len(vals))
            row,d=sp.base_row(tag); assert Fr(sum(q*T[o] for o,q in row.items()),d)==tot,(tag,tot); n[fam]+=1; n['nonzero']+=tot!=0
print(dict(n))
