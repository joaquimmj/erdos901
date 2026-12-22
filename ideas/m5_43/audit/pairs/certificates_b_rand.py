# (b) exact evaluation of the certificate p itself (raw list averaged over G by me) at random / extreme / (iii)-tight admissible X
import sys,json,random
from fractions import Fraction as F
rng=random.Random(5)
pc=lambda z:bin(z).count('1')
for name in sys.argv[1:]:
    f=open(name).read().split('\n'); h,N,K,s,b,D,n=map(int,f[0].split()); q=[(tuple(map(int,l.split()[1:-1])),int(l.split()[-1])) for l in f[1:] if l]
    W=[([6-(5-pc(U)+pc(U&A))*pc(U&B) for U in range(8)]+[6-pc(U&A)*(5-pc(U)+pc(U&B)) for U in range(8)],6*K-(s+pc(A))*(b+pc(B))) for A in range(8) for B in range(8) if not A&B]
    def adm(X):
        return all(any(X[U] and U|A==A for U in range(8)) or any(X[8+U] and not U&A for U in range(8)) for A in range(8)) and all(sum(x*y for x,y in zip(w,X))<=r for w,r in W)
    def p(X):
        t=0
        for k,x in q:
            for z in k: x*=X[z]
            t+=x
        return t
    seen={};tight=0;tots={};nontriv=0
    tries=0
    while len(seen)<4000 and tries<400000:
        tries+=1
        tot=N if tries%3==0 else rng.randint(1,N); mode=rng.randrange(4)
        pool=rng.sample(range(16),rng.randint(2,16)) if mode<3 else [0,8]+rng.sample(range(16),rng.randint(1,3))
        X=[0]*16
        for _ in range(tot): X[rng.choice(pool)]+=1
        if tries%2:  # push to the boundary of (iii)
            for _ in range(40):
                Y=X[:]; Y[rng.choice(pool)]+=1
                if sum(Y)<=N and all(sum(x*y for x,y in zip(w,Y))<=r for w,r in W): X=Y
        X=tuple(X)
        if X in seen or not adm(X): continue
        seen[X]=p(X); tots[sum(X)]=tots.get(sum(X),0)+1
        sl=[r-sum(x*y for x,y in zip(w,X)) for w,r in W]; tight+= min(sl)==0; nontriv+= min(sl[1:])<=1
    print(name,'X tested',len(seen),'totals',min(tots),'..',max(tots),'different totals',len(tots),'tight for (iii)',tight,'negative',sum(z<0 for z in seen.values()),'min',min(seen.values()),flush=True)
