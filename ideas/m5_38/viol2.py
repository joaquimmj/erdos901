import sys,pickle,time,numpy as np; from l4e import *; from cube import *
for v in (25,23):
    M=LP4(v,41,1); x=pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"]; t=time.time(); P=Cube(M)
    print(v,f"[{time.time()-t:.0f}s]"); [print("  ",q) for q in low(P.blk,np.maximum(x,0)*M.col)[:8]]
