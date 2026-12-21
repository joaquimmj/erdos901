# cert.py v K : re-solves the LP of g4/certk_v_K.pkl to a tight dual point and checks the inequality of SPEC section 5 in floating point:
#   c = sum y*row + sum mu*EQ ;   c[ONE]*K + sum over other orbits of max(c,0)*K^d < 0      (columns are scaled by K^d, so x=T/K^d is in [0,1])
import sys,pickle,collections; from l4s import *
v,K=int(sys.argv[1]),int(sys.argv[2]); M=setup(v,K); C=pickle.load(open(f"g4/certk_{v}_{K}.pkl","rb")); nb=len(M.A); assert nb==C["base"]
A=np.vstack([M.A,C["R"]]); tags=C["tags"]; isO=np.array([not isinstance(t,str) and t[0][0]=="o" for t in tags]); isQ=np.array([not isinstance(t,str) and t[0]=="sq" for t in tags]); pl="plain" in C; e=np.ones(len(A)) if pl else np.r_[np.zeros(nb),isO*1.]; ix=C["ix"]; best=None
z,x,y,it=ipm.solve(A[ix],M.E,M.rhs,ns=M.ns,tol=1e-9,maxit=60,stop=lambda po,do,rp,rd: po<(-1e-6 if pl else -1e-3) and rp<(1e-11 if pl else 1e-9) and abs(po-do)<.3*abs(po),e=e[ix]); Y=np.zeros(len(A)); Y[ix]=y
Y[(nb-M.N):nb]=0; c=A.T@Y; E=M.E[:-1]; oth=np.arange(M.N)!=M.one
mu=np.linalg.lstsq(E[:,oth].T,-(c+0)[oth]-0*c[oth],rcond=None)[0]            # first guess, then an LP for the best multipliers of the equalities
from scipy.optimize import linprog
n=len(E); q=linprog(np.r_[E[:,M.one],-E[:,M.one],np.ones(oth.sum())],A_ub=np.hstack([E[:,oth].T,-E[:,oth].T,-np.eye(oth.sum())]),b_ub=-c[oth],bounds=(0,None),method="highs"); mu=q.x[:n]-q.x[n:2*n]
r=c+E.T@mu; val=r[M.one]+np.maximum(r[oth],0).sum(); act=Y>1e-9
print(f"v={v} K={K}: certificate value {val:.3e} (must be <0; sum of order multipliers = {Y[nb:][isO].sum():.3f}), min y {Y.min():.1e}, rows used: base {act[:nb-M.N].sum()}, separated {act[nb:][~isO&~isQ].sum()}, squares {act[nb:][isQ].sum()}, order {collections.Counter(t[0] for t,a in zip(tags,act[nb:]) if a and not isinstance(t,str) and t[0][0]=='o')}, ipm z={z:.5f} it={it}",flush=True)
