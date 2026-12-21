import sys,pickle,time; from l4e import *; from cover import *
v=int(sys.argv[1]); h=int(sys.argv[2]); M=LP4(v,41,1); T=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0)*M.col
t=time.time(); C=Cover(M,h); print("setup",time.time()-t,len(C.X),C.no); t=time.time(); r=C.cut(T,rounds=60,verbose=True); print(time.time()-t,r[0],r[3])
p=r[1]; o=np.argsort(-np.abs(p*(C.W@T)))[:14]; rep={}
for j,c in enumerate(C.mono): rep.setdefault(C.orb[j],c)
print([(rep[q],round(float(p[q]),4),round(float((C.W@T)[q]),4)) for q in o])
