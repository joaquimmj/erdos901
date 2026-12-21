"""price.cpp against a direct evaluation (random cubic, small K)."""
import subprocess, itertools, numpy as np, random
from window import Window
from lp3 import LP
L=LP(5,21,-1); w=Window(L,2,9); m=w.m; K=6; rng=np.random.default_rng(0)
terms={mo:rng.normal() for d in range(4) for mo in itertools.combinations_with_replacement(range(m),d)}
txt="%d %d %d %d\n"%(2,m,K,len(terms))+"".join("%d %d\n"%x for x in w.st)+"".join("%.17g %d %s\n"%(c,len(mo)," ".join(map(str,mo))) for mo,c in terms.items())
out=subprocess.run(["./price"],input=txt,capture_output=True,text=True).stdout.split("\n"); got=[float(l.split()[0]) for l in out[1:] if l]
X=np.array([c for c in itertools.product(range(K+1),repeat=m) if sum(c)<=K]); X=X[w.fails(X)]
val=np.array([sum(c*np.prod([x[j] for j in mo]) for mo,c in terms.items()) for x in X]); val.sort()
print("count",out[0],"direct failing",len(X),"max diff top", np.abs(np.array(got)-val[:len(got)]).max())
