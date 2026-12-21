from theta import *
v,K=21,37; L=LP(5,v,0,True)
for tot,big in ((8,(6,10)),(12,(6,10,14,20)),(16,(20,28,37)),(20,(24,30,37))):
    for spec in ("g","1g"):
        t0=time.time(); M=Master(L,K); M.algorithm(greedy_alg(L,tot,big))
        if "1" in spec: M.algorithm(window_alg(L,1,10,tot,big))
        print(tot,big,spec,M.solve()[0],"%.0fs"%(time.time()-t0),flush=True)
