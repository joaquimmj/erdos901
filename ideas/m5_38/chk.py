# independent slow recomputation: prefix sums S_j = E #{f : its first j points are forced}, straight from the definition; and the class sizes
import sys, random, numpy as np
src=open("simv.py").read().split("E,deg,s2,unc=build()")[0]; sys.argv=["",sys.argv[1],"1","1"]; exec(src)
E,deg,s2,unc=build(); Es=[frozenset(map(int,e)) for e in E]; K=len(Es); R=1500; S=np.zeros(6); alt=np.zeros(6)
n1=np.mean([sum(1 for e in Es if e&f=={y}) for f in Es for y in f])
for _ in range(R):
    t=[random.random() for _ in range(v)]
    for f in Es:
        S[0]+=1
        for j,y in enumerate(sorted(f,key=lambda x:t[x])):
            if not any(e&f=={y} and all(t[z]<t[y] for z in e if z!=y) for e in Es): break
            S[j+1]+=1
        # fast code's version of the same event: number of forced points, any order
    tm=np.array(t); te=tm[E]; L=E[np.arange(K),te.argmax(1)]; A=np.zeros((K,v),bool); A[np.arange(K)[:,None],E]=1; one=(A.astype(int)@A.T.astype(int))==1
    fo=np.zeros((K,v),bool)
    for e in range(K): fo[:,L[e]]|=one[e]&A[:,L[e]]
    alt[5]+=(fo.sum(1)==5).sum()
print(f"v={v} mean class size {n1:.2f}; prefix values 1..5:",np.round(S[1:]/R,3),"fast code, five:",round(alt[5]/R,3))
