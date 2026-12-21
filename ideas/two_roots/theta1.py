#!/usr/bin/env python3
"""One-root theta* with the solver of theta2.py (rows of rlp.py, cuts of blue2.py, x first).  Usage: theta1.py n v K d [w] [-v]   : sharper cuts of bluesharp.py unless --old.  FLOATING POINT"""
import sys, time
import theta2
from rlp import RLP
from blue2 import Blue2
from bluesharp import Blue2s
t=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; M=RLP(*a[:4],a[4] if len(a)>4 else 0,True,rootmax=True); G=(Blue2 if '--old' in sys.argv else Blue2s)(M)
S=theta2.Theta(M,G,"-v" in sys.argv); print(*a,S.run(stop=False,tol=1e-3),"rounds",len(S.log),"%.0fs"%(time.time()-t),flush=True)
