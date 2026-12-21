# theta.py v K : max over the cut/pair LP of the chain bound (concave in T); K excluded if theta < 1
import sys, numpy as np
from chain2 import *
v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP(5,v,0,True); C=Chain(M,K); L=Primal(M,K); h=L.h
z,T=L.solve()
if z>1e-7: print(f"v={v} K={K} excluded by the LP alone"); sys.exit()
h.changeColBounds(M.N,0.,0.); h.changeColCost(M.N,0.); h.addVar(-10.,10.); th=M.N+1; h.changeColCost(th,-1.)
best=9
for n in range(200):
    x,row,c,kd=C.row(T) if n else C.row(T); r=np.r_[row*K*K,0.,-1.]; idx=np.nonzero(r)[0].astype(np.int32); h.addRow(-c,1e30,len(idx),idx,r[idx]); h.run()
    s=np.array(h.getSolution().col_value); T=s[:M.N]*K*K; ub=s[th]
    if ub-C.row(T)[0]<1e-4: break
x=C.row(T); D2=sum(i*T[M.Nv(i)] for i in range(M.i0,6))
print(f"v={v} K={K} theta*={ub:.4f} rounds={n} N0..4={[round(T[M.Nv(i)]/2,1) if i>=M.i0 else 0 for i in range(5)]} S={[round(T[i]) if i>=0 else 0 for i in C.S]} sum d^2={D2:.0f} kinds={x[3]}")
