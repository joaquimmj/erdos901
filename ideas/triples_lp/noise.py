"""One-root LP with rows at rounding-noise level removed.  args: n v K d w"""
import sys,numpy as np,time
from rlp import RLP
n,v,K,d,w=map(int,sys.argv[1:6]); t=time.time(); M=RLP(n,v,K,d,w,True)
a=np.abs(M.R[:,1:]).max(1); bad=(a<1e-9)
# natural size of a row: an x-edge row is ~1/C(v-1,n); compare with the K^2 scaled constant too
small=np.sort(a[a>0])[:3]; keep=~bad; nb=int(bad.sum()); M.R=M.R[keep]; M.tags=[t for t,k in zip(M.tags,keep) if k]
z,l,mu=M.run(); print(n,v,K,d,"w",w,"dropped",nb,"smallest row max",["%.1e"%x for x in small],"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open","%.0fs"%(time.time()-t),flush=True)
