import sys
from crit import *
n,v,K=map(int,sys.argv[1:4]); pr="--pairs" in sys.argv; M=LP(n,v,1,pr)
while 1:
    z,mu=run(M,K,40,60,False)
    print(v,K,"%.2e"%z,"ncut",sum(t[0]=="G" for t in M.tags),flush=True)
    if z>-1e-8: break
    K+=1
