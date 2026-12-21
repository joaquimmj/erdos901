# gold.py : every row used must hold on REAL non-2-colourable 5-uniform hypergraphs (soundness test of the whole method)
import sys, itertools, random, numpy as np
from l4e import *; from collections import Counter
def noncol(E,v):
    ms=[sum(1<<x for x in e) for e in E]; S=np.arange(1<<(v-1),dtype=np.int64); ok=np.ones(len(S),bool)
    bad=np.zeros(len(S),bool)
    for m in ms: a=S&m; bad|=(a==m)|(a==0)
    return bool(bad.all())
def Tvec(M,E):
    v,K=M.v,len(E); E=np.array(E); A=np.zeros((K,v),np.int64); A[np.arange(K)[:,None],E]=1; I2=A@A.T; I3=np.einsum("ax,bx,cx->abc",A,A,A); w=17**np.arange(15); key={tuple(int(x) for x in m[1:]):i for m,i in zip(*M.ot[4])}; cnt=Counter(); T=np.zeros(M.N)
    for a in range(K):
        for b in range(K):
            I4=np.einsum("x,x,cx,dx->cd",A[a],A[b],A,A); ab=I2[a,b]; ac=I2[a][:,None]; ad=I2[a][None,:]; bc=I2[b][:,None]; bd=I2[b][None,:]; cd=I2; abc=I3[a,b][:,None]; abd=I3[a,b][None,:]; acd=I3[a]; bcd=I3[b]; o=np.ones((K,K),int)
            r={15:I4,7:abc-I4,11:abd-I4,13:acd-I4,14:bcd-I4,3:ab-abc-abd+I4,5:ac-abc-acd+I4,9:ad-abd-acd+I4,6:bc-abc-bcd+I4,10:bd-abd-bcd+I4,12:cd-acd-bcd+I4}
            for j in range(4): r[1<<j]=5-sum(r[k] for k in r if k>>j&1 and k!=1<<j)
            u,c=np.unique(sum((r[k]*o)*w[k-1] for k in range(1,16)).ravel(),return_counts=True)
            for x,y in zip(u,c): cnt[int(x)]+=int(y)
    for x,y in cnt.items():
        t=[]
        for _ in range(15): t.append(x%17); x//=17
        T[key[tuple(t)]]=y
    return T
def toft():
    F=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]; E=[tuple(f)+(7+i,12+i) for f in F for i in range(5)]
    E+=[tuple((7 if s>>i&1 else 12)+i for i in range(5)) for s in range(32) if bin(s).count("1")%2]; return E,17
def split(E,v,seed):   # other non-2-colourable examples: add random edges (keeps non-2-colourability), pads vertices covered by extra edges
    rng=random.Random(seed); E=set(tuple(sorted(e)) for e in E); V=v+rng.randrange(0,4)
    while True:
        deg=Counter(x for e in E for x in e); un=[p for p in itertools.combinations(range(V),2) if not any(p[0] in e and p[1] in e for e in E)]
        if not un and min(deg[x] for x in range(V))>=-(-(V-1)//4): return sorted(E),V
        p=rng.choice(un) if un else (0,1); E.add(tuple(sorted(set(p)|set(rng.sample([x for x in range(V) if x not in p],3)))))
if __name__=="__main__":
    s=int(sys.argv[1]); E,v=toft(); E=[tuple(sorted(e)) for e in E]
    if s: E,v=split(E,v,s)
    K=len(E); assert len(set(E))==K; print(f"example {s}: v={v} K={K} non-2-colourable: {noncol(E,v)}",flush=True); M=LP4(v,K); m3=M3(M); T=Tvec(M,E); x=T/M.col
    print("  equalities max error",abs(M.E@x-M.rhs).max()); val=M.R@x; print(f"  base rows {len(val)}: min {val.min():.2e} ({M.tags[int(val.argmin())]})",flush=True)
    T1=T; C=chain2.Chain(m3,K); a=[crow(M,C,T)[0]]; CE=[ChainE(M,k) for k in (1,2,3,4)]; a+=[erow(M,c,T)[0] for c in CE]; print("  order bounds at T(H), all must be >= 1:",np.round(a,4),flush=True)
    M.env["NF"]="2223"; R,tg=seprows(M,x,3000,50); print("  random separated rows violated by H:",len(R),tg[:3])
