# sensitivity of theta* to side information (exploration only, these are NOT proved constraints)
import sys, numpy as np
from chain2 import *
v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP(5,v,0,True); C=Chain(M,K)
D2=np.zeros(M.N)
for i in range(M.i0,6): D2[M.Nv(i)]=i
q,r=divmod(5*K,v); reg=r*(q+1)**2+(v-r)*q*q
def theta(extra):
    L=Primal(M,K); h=L.h
    for row,lo,hi in extra:
        x=row*K*K; idx=np.nonzero(x)[0].astype(np.int32); h.addRow(lo,hi,len(idx),idx,x[idx])
    z,T=L.solve()
    if z>1e-7: return None,None
    h.changeColBounds(M.N,0.,0.); h.changeColCost(M.N,0.); h.addVar(-10.,10.); th=M.N+1; h.changeColCost(th,-1.)
    for n in range(100):
        x,row,c,kd=C.row(T); r=np.r_[row*K*K,0.,-1.]; idx=np.nonzero(r)[0].astype(np.int32); h.addRow(-c,1e30,len(idx),idx,r[idx]); h.run(); s=np.array(h.getSolution().col_value); T=s[:M.N]*K*K
        if s[th]-C.row(T)[0]<1e-4: break
    return s[th],T
def unit(i): e=np.zeros(M.N); e[M.Nv(i)]=1; return e
out=[]
for name,ex in (("none",[]),("regular",[(D2,0,reg)]),("sum d^2 <= reg+60",[(D2,0,reg+60)]),("N4=0",[(unit(4),0,0)]),("N3=N4=0",[(unit(4),0,0),(unit(3),0,0)]),("regular,N4=0",[(D2,0,reg),(unit(4),0,0)]),("regular,N4<=5",[(D2,0,reg),(unit(4),0,10)])):
    t,T=theta(ex); out.append(f"{name}: "+("infeasible" if t is None else f"{t:.3f}"))
print(f"v={v} "+" | ".join(out))
