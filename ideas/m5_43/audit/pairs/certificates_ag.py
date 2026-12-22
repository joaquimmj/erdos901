# v=25, K=42 at true size: AG(2,5) (30 lines, every pair covered) + 12 random 5-sets.  (iii) on random placements, p(X)>=0 when (i) holds, exact E p from T vs Monte Carlo
import random,json,math
from itertools import product
from collections import Counter
from fractions import Fraction as F
from math import comb,perm
import numpy as np, mine
rng=random.Random(3); pc=lambda z:bin(z).count('1')
L=[frozenset(5*x+(a*x+b)%5 for x in range(5)) for a in range(5) for b in range(5)]+[frozenset(5*x+y for y in range(5)) for x in range(5)]
E=set(L)
while len(E)<42: E.add(frozenset(rng.sample(range(25),5)))
E=sorted(map(sorted,E)); v,K,h,s=25,42,3,11
assert all(any(a in e and b in e for e in E) for a in range(25) for b in range(a))
f=open('q42_0.txt').read().split('\n'); q=[(tuple(map(int,l.split()[1:-1])),int(l.split()[-1])) for l in f[1:] if l]
B=np.array([sum(1<<x for x in e) for e in E])
# T_4 by regions sizes: encode types with numpy
T={}
memb=np.zeros((42,25),int)
for i,e in enumerate(E): memb[i,e]=1
n4=Counter()
idx=np.array(list(product(range(42),repeat=2)))
for i in range(42):
    for j in range(42):
        code=memb[i]+2*memb[j]+4*memb[idx[:,0]]+8*memb[idx[:,1]]
        cnt=np.zeros((len(idx),16),int)
        for x in range(25): np.add.at(cnt,(np.arange(len(idx)),code[:,x]),1)
        u,c=np.unique(cnt,axis=0,return_counts=True)
        for a,b in zip(u,c): n4[tuple(map(int,a))]+=int(b)
T4=n4; assert sum(T4.values())==42**4
p=[r['p'] for r in json.load(open('../../exact42/certs/c_25_42.json'))['rows'] if r['f']=='cov'][0]; d=mine.pdict(p); den=perm(v,h)*comb(v-h,s)
val=F(d[()])
def T_r(r):
    if r==4: return T4
    return Counter(tuple(int(c) for c in np.bincount(sum(memb[t[i]]<<i for i in range(r)),minlength=1<<r)) for t in product(range(42),repeat=r))
for r in (1,2,3,4):
    for m,c in T_r(r).items():
        val+=F(c*sum(int(d[k])*x for k,x in mine.law(m,h,s).items() if k in d),den)
print('exact E p =',float(val),flush=True)
ks=list(q); vals=[];n1=neg=0;tight=0
A3=[(A,C) for A in range(8) for C in range(8) if not A&C]
M=20000
XX=np.zeros((M,16))
for z in range(M):
    o=rng.sample(range(25),25);S=set(o[3:14]);X=[0]*16
    for e in E:
        U=sum(1<<i for i in range(3) if o[i] in e); out=[x in S for x in e if x not in o[:3]]
        if all(out): X[U]+=1
        elif not any(out): X[8+U]+=1
    for A,C in A3:
        l=sum((6-(5-pc(U)+pc(U&A))*pc(U&C))*X[U]+(6-pc(U&A)*(5-pc(U)+pc(U&C)))*X[8+U] for U in range(8)); r=6*K-(11+pc(A))*(11+pc(C)); assert l<=r; tight+=l==r
    XX[z]=X
P=np.zeros(M)
for k,x in q:
    t=np.full(M,float(x))
    for c in k: t*=XX[:,c]
    P+=t
for z in range(M):
    X=XX[z]
    if all(any(X[U] and U|A==A for U in range(8)) or any(X[8+U] and not U&A for U in range(8)) for A in range(8)): n1+=1; neg+=P[z]<-1
print('placements',M,'(iii) violations 0, tight',tight,'; satisfy (i):',n1,'with p<0:',neg,'; MC mean',P.mean(),'+-',P.std()/M**.5,'z',(P.mean()-float(val))/(P.std()/M**.5))
