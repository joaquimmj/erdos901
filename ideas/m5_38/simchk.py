# soundness check of the order bounds on concrete hypergraphs: linear bound at T(H) versus simulated truth
import sys, random, itertools, numpy as np
from l4c import *; from chaine import ChainE
v,seed,mode=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; rng=np.random.default_rng(seed); random.seed(seed); K=37; M=LP4(v,K); m3=M3(M)
# hypergraph: random, or with many twins / big overlaps (to stress the overlap terms)
E=set()
while len(E)<K:
    if mode=="twin" and E and random.random()<.6: e=set(random.choice(sorted(E))); e.remove(random.choice(sorted(e))); e.add(random.randrange(v))
    elif mode=="tri" and E and random.random()<.6: e=set(random.sample(sorted(random.choice(sorted(E))),3))|set(random.sample(range(v),2))
    else: e=set(random.sample(range(v),5))
    if len(e)==5: E.add(tuple(sorted(e)))
E=np.array(sorted(E)); A=np.zeros((K,v),np.int64); A[np.arange(K)[:,None],E]=1
# T vector: sizes of all intersections of 4-tuples -> region sizes
I2=A@A.T; I3=np.einsum("ax,bx,cx->abc",A,A,A); T=np.zeros(M.N); w=17**np.arange(15); key={}
for m,i in zip(*M.ot[4]): key[tuple(int(x) for x in m[1:])]=i
from collections import Counter; cnt=Counter()
for a in range(K):
    for b in range(K):
        I4=np.einsum("x,x,cx,dx->cd",A[a],A[b],A,A); ab=I2[a,b]; ac=I2[a][:,None]; ad=I2[a][None,:]; bc=I2[b][:,None]; bd=I2[b][None,:]; cd=I2; abc=I3[a,b][:,None]; abd=I3[a,b][None,:]; acd=I3[a]; bcd=I3[b]; o=np.ones((K,K),int); 
        r={15:I4,7:abc-I4,11:abd-I4,13:acd-I4,14:bcd-I4,3:ab-abc-abd+I4,5:ac-abc-acd+I4,9:ad-abd-acd+I4,6:bc-abc-bcd+I4,10:bd-abd-bcd+I4,12:cd-acd-bcd+I4}
        for j in range(4): r[1<<j]=5-sum(r[k] for k in r if k>>j&1 and k!=1<<j)
        u,c=np.unique(sum((r[k]*o)*w[k-1] for k in range(1,16)).ravel(),return_counts=True)
        for x,y in zip(u,c): cnt[int(x)]+=int(y)
for x,y in cnt.items():
    t=[]; z=x
    for _ in range(15): t.append(z%17); z//=17
    T[key[tuple(t)]]=y
assert abs((M.E@(T/M.col))-M.rhs).max()<1e-9; print("equalities hold on T(H); N0..4 =",[int(T[m3.Nv(i)]/2) for i in range(5)])
one=(I2==1); R=6000
def sim(k):
    s1=s2=ex=0
    for _ in range(R):
        t=rng.random(v)
        if k is not None: e0=E[rng.integers(K)].copy(); rng.shuffle(e0); t[e0[:k]]=-rng.random(k); t[e0[k:]]=1+rng.random(5-k)
        te=t[E]; o=te.argsort(1); la=E[np.arange(K),o[:,4]]; fo=np.zeros((K,v),bool)
        for e in range(K): fo[:,la[e]]|=one[:,e]&(A[:,la[e]]>0)
        f=E[np.arange(K)[:,None],o]; tf=np.take_along_axis(te,o,1); F=fo[np.arange(K)[:,None],f]
        a=(tf[:,0]>=0)&(tf[:,0]<1)&F[:,0]; b=a&(F[:,1]|(tf[:,1]>=1)); s1+=a.sum(); s2+=b.sum(); ex+=b.any()
    return s1/R,s2/R,ex/R
c=chain2.Chain(m3,K); val,_,_,_=c.row(T); s=sim(None); print(f"[{mode} v={v}] uniform order: bound {val:.4f} >= P(some f) {s[2]:.4f};   sum_f first two forced {s[1]:.4f}")
for k in (1,2,3,4):
    C=ChainE(M,k); x,_=C.row(T); s=sim(k); print(f"[{mode} v={v}] e0 {k} first {5-k} last: bound {x:.4f} >= P(some f) {s[2]:.4f};   sum_f one forced {s[0]:.4f}, two forced {s[1]:.4f}  {'ok' if x>=s[2]-.02 else 'VIOLATION'}",flush=True)
