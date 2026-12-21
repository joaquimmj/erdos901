import time,sys
from window import Window
from lp3 import LP
L=LP(5,21,-1)
for s,k,tot in ((3,9,4),(3,9,5)):
    t0=time.time(); w=Window(L,s,k); X=w.points(tot,(8,)); F=w.fails(X); print(s,k,tot,"mon",len(w.mon),"pts",len(X),"failing",F.sum(),"%.0fs"%(time.time()-t0),flush=True)
