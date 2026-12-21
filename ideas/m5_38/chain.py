# ideal values of the chain bounds for a homogeneous structure: K sum_f E[prod], n rows per class, each point outside f in `mu` rows of a class on average
import numpy as np
rng=np.random.default_rng(1); t=np.sort(rng.random((400000,5)),axis=1)
def g(t,n,ov):   # n rows, ov of them meeting the already-early set in one point
    ov=min(ov,n); return 1-(1-t**3)**ov*(1-t**4)**(n-ov)
for v,n1 in ((19,8.0),(21,7.4),(23,6.8),(25,6.2)):   # n1 = mean number of edges meeting f exactly in a given point
    K=37; mu=n1*4/(v-5); r=[]
    c1=1-(1-t[:,0]**4)**n1; c2=c1*g(t[:,1],n1,4*mu*.9)
    # after two early rows: about 7.5 early points; expected rows by overlap (hypergeometric)
    from math import comb
    def h(t,n,m):
        N=v-5; p=0
        lam=np.zeros(len(t)); 
        for s in range(4): lam-=n*comb(4,s)*np.prod([m-i for i in range(s)])*np.prod([N-m-i for i in range(4-s)])/np.prod([N-i for i in range(4)])*np.log1p(-t**(4-s))
        return 1-np.exp(-lam)
    c2b=c1*h(t[:,1],n1,4.); c3=c2b*h(t[:,2],n1,7.2); c4=c3*h(t[:,3],n1,9.8); c5=c4*h(t[:,4],n1,12.)
    print(v,"chain 1..5:",[round(K*x.mean(),3) for x in (c1,c2,c2b,c3,c4,c5)])
