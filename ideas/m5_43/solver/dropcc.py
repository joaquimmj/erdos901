# dropcc.py in out: copy of a state without the active rows of the families that SPEC does not contain
import sys,pickle,numpy as np,l14
P=pickle.load(open(sys.argv[1],"rb")); v=int(P.get("v") or sys.argv[3]); a=np.array(P["act"]).astype(bool); D=l14.Drv(v,43,1,Rmax=2)
bad=np.array([t.startswith(("I","T","F","CC","DD")) for t in D.tag]); print("removed",list(D.tag[a&bad])); P["act"]=a&~bad; pickle.dump(P,open(sys.argv[2],"wb"))
