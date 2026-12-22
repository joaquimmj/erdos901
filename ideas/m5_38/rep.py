# rep.py: cheapest repair r(t), a degree-4 polynomial in the total t, with r(t) >= worst violation at every total t
import numpy as np
from math import factorial
from scipy.optimize import linprog
def tpow(C):
    """coefficient vectors (orbit basis) of t^0..t^4"""
    U=np.zeros((5,C.no))
    for j,c in enumerate(C.mono):
        m=factorial(len(c))
        for x in set(c): m//=factorial(c.count(x))
        U[len(c),C.orb[j]]+=m
    return U
def repair(C,e,X,val):
    need=np.zeros(C.Nt+1); np.maximum.at(need,X.sum(1).astype(int),-val); return repair_need(C,e,need)
def repair_need(C,e,need):
    """need[t] = worst -p(X) over covering X with total t.  returns (cost, polynomial to add)"""
    if not hasattr(C,"U"): C.U=tpow(C)
    N=len(need)-1; s=need.max()
    if s<=0: return 0.,np.zeros(C.no)
    V=np.vander(np.arange(N+1)/N,5,increasing=True); mom=np.array([C.U[j]@e/N**j for j in range(5)])
    r=linprog(mom,A_ub=-V,b_ub=-(1.01*need/s+1e-9),bounds=[(None,None) if C.U[j].any() else (0,0) for j in range(5)],method="highs")
    if r.status: return np.inf,None
    c=r.x*s; q=sum(c[j]/N**j*C.U[j] for j in range(5)); return float(q@e),q
