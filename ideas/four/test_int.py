"""Direct enumeration of the sets S for the integrality rows im, ip on a small random hypergraph: exact match of every row."""
import random, itertools as it, numpy as np, four as f, math
from test_real import dist
n=21; r=random.Random(5); H=list({frozenset(r.sample(range(12),5)) for _ in range(9)}); K=float(len(H)); O=f.Orders(n); y=dist(O,H)
for mode,s in((0,4),(0,5),(1,2),(1,1)):
    cls={}
    for S in it.combinations(range(n),s):
        S=frozenset(S); R=sum((not S&h or S>=h) if mode==0 else S<=h for h in H)
        for E,F in it.permutations(H,2):
            q=cls.setdefault((len(E&F),(len(S-E-F),len((S&E)-F),len((S&F)-E),len(S&E&F))),[0,0]); q[0]+=(R-1)*(R-2); q[1]+=(R-2)*(R-3)
    w=0; c=0
    for l in f.int_rows(O,K,mode,[s],(1,2),raw=True):
        for k,row in zip(l.keyf,l.R):
            i,kk,b=k[1],k[2],k[3:]; q=cls.get((i,b),[0,0]); W=math.prod(map(math.comb,(n-10+i,5-i,5-i,i),b)); t=q[kk-1]/(len(H)*(len(H)-1))/W; w=max(w,abs(t-row@y[l.cols])); c+=1
    print('mode',mode,'|S|',s,'rows',c,'max error %.1e'%w)
