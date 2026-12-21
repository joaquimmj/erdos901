import sys,pickle,time,numpy as np; from l4e import *; from panel import Panel; from blocks3 import Blocks3
v,K,pf=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; M=LP4(v,K,1); x=pickle.load(open(f"g4/{pf}_{v}_{K}.pkl","rb"))["x"]; T=np.maximum(x,0)*M.col
def low(blk,n=6):
    o=[]
    for name,k,A,B,co,i in blk:
        m=len(k); X=np.bincount(A*m+B,co*T[i],m*m).reshape(m,m); X=(X+X.T)/2; d=np.sqrt(np.maximum(np.diag(X),1e-9*np.diag(X).max())); o.append((round(float(np.linalg.eigvalsh(X/d/d[:,None])[0]),4),m,name))
    return sorted(o,key=lambda q:q[0])[:n]
h0=lambda h:(v-h)//2
for ker in ((0,),(1,2,3)):
    jobs=[(h,h0(h)-j) for h in (1,2,3,4) for j in (0,1,2,3)]
    if ker!=(0,): jobs=[(h,h0(h)-j) for h in (1,2,3,4) for j in (0,1)]
    for hh in (1,2,3,4):
        t=time.time(); P=Panel(M,jobs=tuple(j for j in jobs if j[0]==hh),kernels=ker); print("panel",ker,"h",hh,low(P.blk,4),f"[{time.time()-t:.0f}s]",flush=True); del P
B=Blocks3(M,groups=("G1","G3")); print("G1,G3",low(B.blk,4)); print("G3 rows",len(B.cuts(T)),flush=True)
