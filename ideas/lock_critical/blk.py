"""rooted LP + blue2 cuts, with/without lock rows: prints final blue2 sum (needs >1 for... see blue2) . blk.py n v K d lock"""
import sys,os,time,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../triples_lp"))
from rlp import RLP
from blue2 import Blue2
from rlock import rows
n,v,K,d,lock=map(int,sys.argv[1:6]); t0=time.time(); M=RLP(n,v,K,d,0,True,rootmax=True)
if lock: R,tg=rows(M); M.add(R,tg); M.act=None
G=Blue2(M); z,l,mu=M.run(cuts=G.cuts,maxr=60); print(n,v,K,d,"lock" if lock else "base","margin %.2e"%z,"blue2 last sum %.4f"%getattr(G,"last",-1),"%.0fs"%(time.time()-t0),{k:round(x,8) for k,x in l.items() if k[0] in "ABC"},flush=True)
