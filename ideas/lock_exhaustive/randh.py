"""Random pair-covering-ish 5-uniform hypergraph with K edges: local search on (uncovered pairs, degree balance).  randh(v,K,seed)"""
import random, itertools, math
def randh(v,K,seed,steps=60000):
    R=random.Random(seed); H=[tuple(R.sample(range(v),5)) for _ in range(K)]; cod=[[0]*v for _ in range(v)]
    for e in H:
        for a in e:
            for b in e: cod[a][b]+=a!=b
    H=[list(e) for e in H]
    for it in range(steps):
        T=0.6*(1-it/steps)+0.02; i=R.randrange(K); e=H[i]; j=R.randrange(5); a=e[j]; b=R.randrange(v)
        if b in e: continue
        dl=0
        for q in e:
            if q!=a: x=cod[a][q]; y=cod[b][q]; dl+=((x-1)**2-0*0)*-1+(x-2)**2+(y)**2-(y-1)**2
        if dl<=0 or R.random()<math.exp(-dl/T):
            for q in e:
                if q!=a: cod[a][q]-=1;cod[q][a]-=1;cod[b][q]+=1;cod[q][b]+=1
            e[j]=b
    unc=sum(cod[a][b]==0 for a in range(v) for b in range(a)); return [tuple(sorted(e)) for e in H],unc
