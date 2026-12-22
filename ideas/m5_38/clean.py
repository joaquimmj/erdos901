# clean.py in out: a start state without any three-vertex cover (only polynomials checked by the exact programs may be reused)
import pickle,sys,numpy as np
q=pickle.load(open(sys.argv[1],"rb")); k=[i for i,x in enumerate(q["info"]) if x[0]!="cov3"]; n=len(q["info"]); q["cuts"]=[q["cuts"][i] for i in k]; q["info"]=[q["info"][i] for i in k]
for z in ("dual","U","names"): q.pop(z,None)
pickle.dump(q,open(sys.argv[2],"wb")); print(sys.argv[2],n,"->",len(k),sorted(q))
