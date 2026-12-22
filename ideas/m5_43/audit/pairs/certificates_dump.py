# own symmetrisation: integer |G|*lcm*p averaged; prints  N K s b scale, then monomials "deg c.. coef"
import sys,json
from fractions import Fraction as F
from itertools import permutations
from math import lcm
from collections import defaultdict
f,out=sys.argv[1:3]; c=json.load(open(f)); v,K=c['v'],c['K']; j=0
for i,r in enumerate(c['rows']):
    if r['f']!='cov': continue
    h,s=r['h'],r['s'];H=1<<h;b=v-h-s;N=K-(s*b+5)//6
    q=defaultdict(F);G=[]
    for pi in permutations(range(h)):
        g=[sum(1<<pi[t] for t in range(h) if u>>t&1) for u in range(H)]
        G.append(g+[H+x for x in g])
        if s==b: G.append([H+x for x in g]+g)
    for k,x in r['p']:
        for g in G: q[tuple(sorted(g[z] for z in k))]+=F(x)/len(G)
    D=1
    for x in q.values(): D=lcm(D,x.denominator)
    q={k:int(x*D) for k,x in q.items() if x}
    with open('%s_%d.txt'%(out,j),'w') as fh:
        print(h,N,K,s,b,D,len(q),file=fh)
        for k,x in q.items(): print(len(k),*k,x,file=fh)
    print(i,h,N,K,s,b,'scale',D,'mono',len(q),'size',sum(abs(x)*N**len(k) for k,x in q.items())); j+=1
