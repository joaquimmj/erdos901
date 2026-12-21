import sys, random, itertools, numpy as np
v=int(sys.argv[1]); seed=int(sys.argv[2]); R=int(sys.argv[3]); random.seed(seed); rng=np.random.default_rng(seed)
def build():
    E=[];cod=np.zeros((v,v));deg=np.zeros(v)
    while len(E)<37:
        C=np.argsort(rng.random((400,v)),axis=1)[:,:5]; co=[(3*sum(cod[a,b]**2 for a,b in itertools.combinations(c,2))+.1*(deg[c]**2).sum(),tuple(sorted(c))) for c in C]
        e=min(x for x in co if x[1] not in E)[1]; E.append(e); deg[list(e)]+=1
        for a,b in itertools.permutations(e,2): cod[a,b]+=1
    iu=np.triu_indices(v,1); return np.array(E),deg,int((cod[iu]*(cod[iu]-1)/2).sum()),int((cod[iu]==0).sum())
E,deg,s2,unc=build(); K=len(E); A=np.zeros((K,v),bool); A[np.arange(K)[:,None],E]=1; one=(A.astype(int)@A.T.astype(int))==1
tm=rng.random((R,v)); te=tm[:,E]; la=E[np.arange(K),te.argmax(2)]; fi=E[np.arange(K),te.argmin(2)]     # last / first vertex of each edge
crit=five=0; gb=0; hist=np.zeros(6)
for r in range(R):
    L=la[r]; crit+=len(set(L)&set(fi[r]))
    forced=np.zeros((K,v),bool)            # forced[f,y]: some e last at y with e&f={y}
    for e in range(K): forced[:,L[e]]|=one[e]&A[:,L[e]]
    c=forced.sum(1); five+=(c==5).sum()
    blue=np.zeros(v,bool)
    for x in np.argsort(tm[r]):
        for e in np.nonzero(L==x)[0]:
            if blue[E[e]].sum()==0: blue[x]=True; break
    gb+=(blue[E].all(1)).sum()
print(f"v={v} sum C(codeg,2)={s2} uncovered={unc} deg {int(deg.min())}-{int(deg.max())}: E[#critical]={crit/R:.3f}  E[#five forced]={five/R:.3f}  E[#greedy blue edges]={gb/R:.4f}")
