import sys, time
from theta import Theta
from local import Place
from blocks import pivot_family
import numpy as np
v,d=int(sys.argv[1]),int(sys.argv[2]); opts=dict(a.split("=") for a in sys.argv[3:])
Th=Theta(5,v,37,d); P=Place(Th.M,"first")
Th.add_family(pivot_family(P,Th.M,classes="one"))
th,T=Th.solve(solver=opts.get("s","ipm"),verb=True); print(th, Th.time)
