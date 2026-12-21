import numpy as np, itertools as it, random
from fractions import Fraction as Fr
def rand_H(rng,v,K):
    E=set()
    while len(E)<K: E.add(tuple(sorted(rng.sample(range(v),5))))
    return sorted(E)
def fano51():
    fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
    E=[tuple(sorted(F+(7+i,12+i))) for F in fano for i in range(5)]
    return E+[tuple(sorted(t)) for t in it.product(*((7+i,12+i) for i in range(5))) if sum(x<12 for x in t)%2]
def T_vec(E,orbit,size,v):
    """T per orbit from inclusion-exclusion on intersections of masks; numpy, all ordered triples x last edge"""
    K=len(E); M=np.array([sum(1<<x for x in e) for e in E],dtype=np.int64); pc=lambda a:np.array([bin(x).count('1') for x in range(1<<13)],dtype=np.int8)
    tb=pc(0); cnt=lambda a: tb[a&8191]+tb[(a>>13)&8191]
    from collections import Counter
    tot=Counter(); idx=np.arange(K)
    pair=cnt(M[:,None]&M[None,:]).astype(np.int64)
    for a in range(K):                                # ordered (a,b,c,d) with a<=b<=c<=d and multiplicity
        b,c,d=np.meshgrid(idx[a:],idx[a:],idx[a:],indexing='ij'); ok=(b<=c)&(c<=d); b,c,d=b[ok],c[ok],d[ok]
        A,B,C_,D=M[a],M[b],M[c],M[d]
        q=[pair[a,b],pair[a,c],pair[a,d],pair[b,c],pair[b,d],pair[c,d],cnt(A&B&C_),cnt(A&B&D),cnt(A&C_&D),cnt(B&C_&D),cnt(A&B&C_&D)]
        key=np.zeros(len(b),np.int64)
        for x in q: key=key*6+x
        ab,bc,cd=(b==a),(b==c),(c==d); runs=ab*4+bc*2+cd*1
        mult=np.array([24,12,12,4,12,6,4,1])[runs]     # runs: abcd equalities -> orderings
        u,inv=np.unique(key,return_inverse=True); w=np.bincount(inv.ravel(),weights=mult)
        for x,y in zip(u.tolist(),w.tolist()): tot[x]+=int(y)
    assert sum(tot.values())==K**4
    T=[0]*len(size)
    for key,n in tot.items():
        q=[]
        for _ in range(11): q.append(key%6); key//=6
        abcd,bcd,acd,abd,abc,cd,bd,bc,ad,ac,ab=q
        I={(0,):5,(1,):5,(2,):5,(3,):5,(0,1):ab,(0,2):ac,(0,3):ad,(1,2):bc,(1,3):bd,(2,3):cd,(0,1,2):abc,(0,1,3):abd,(0,2,3):acd,(1,2,3):bcd,(0,1,2,3):abcd}
        m=[0]*16
        for s in range(1,16):
            S={i for i in range(4) if s>>i&1}
            m[s]=sum((-1)**(len(X)-len(S))*n_ for X,n_ in I.items() if S<=set(X))
        m[0]=v-sum(m); T[orbit[tuple(m)]]+=n
    assert all(t%s==0 for t,s in zip(T,size)); return [t//s for t,s in zip(T,size)]
