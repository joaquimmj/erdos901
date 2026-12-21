# l4.py v K : level-4 LP (cuts, pairs, degrees) with all base rows, dense interior point
import sys,time; from lp4 import *; import ipm
def setup(v,K,w=0,thr=2):
    M=LP4(v,K,w,thr); keep=np.abs(M.R).max(1)>0; M.A=np.vstack([M.R[keep],np.eye(M.N)]); M.ns=ipm.nullspace(M.E,M.rhs); return M
if __name__=="__main__":
    v,K=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); M=setup(v,K); t1=time.time()-t0
    z,x,y,it=ipm.solve(M.A,M.E,M.rhs,ns=M.ns,tol=1e-8,maxit=60,verbose=len(sys.argv)>3)
    print(f"v={v} K={K}: z*={z:.3e} {'EXCLUDED (float)' if z<-1e-7 else 'feasible'} rows={len(M.A)} dim={M.ns[1].shape[1]} it={it} [{t1:.0f}+{time.time()-t0-t1:.0f}s]",flush=True)
