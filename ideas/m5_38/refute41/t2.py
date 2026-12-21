# cached coefficient files = freshly compiled binary; saved points re-evaluated; h=0 with v even; T(toft) with an independent T
import sys; sys.path.insert(0,"../refute41")
from common import *; import pickle,filecmp,glob,traceback; from panel import Panel; from path2 import Path2; from blocks3 import Blocks3,eig
A=R+"/g4/"; M=model(23,41); x=pickle.load(open(A+"path2_pt41.pkl","rb"))["x"]; T=x*M.col; print("x min",x.min(),"equalities",np.abs(M.E@x-M.rhs).max())
P=Panel(M,((1,None),(2,None),(3,None),(4,None),(5,None)),kernels=(0,))
for f in sorted(glob.glob("g4/panel_23_*"))+["g4/bl3_23_11.bin"]:
    if os.path.exists(f): print(f,"same as cached:",filecmp.cmp(f,A+f[3:],False) if os.path.exists(A+f[3:]) else "no cache")
print("panel eigenvalues",[(b[3],round(float(b[0]),3)) for b in eig(P,T)][:5])
H=Path2(M); 
for r,n,p in H.cuts(T): print("path2 cut",n,p[1],"".join(map(str,p[2])),r@T/41,(r@T)/np.abs(r*M.col).max())
print("G1,G3 smallest",eig(Blocks3(M,("G1","G3")),T)[:2])
E_,v=toft(); M=model(17,51); T=tvec(M,E_); N=[sum(set(f)&set(e)=={y} for f in E_) for e in E_ for y in e]; print("toft equalities",np.abs(M.E@(T/M.col)-M.rhs).max(),"min N_x",min(N))
P=Panel(M,((1,None),(2,5),(3,None),(4,None),(4,3),(5,6))); print("toft panel",eig(P,T)[0]); B=Blocks3(M,("G1","G3")); print("toft G1 G3",eig(B,T)[0],"rows min",min(r@T for r in B.rows.values())); H=Path2(M); print("toft path2 cuts",len(H.cuts(T)),"best",[H.best(q,T)[0][0]/(51 if q else 1) for q in (0,1)])
try: Panel(model(10,10),((0,None),)); print("h=0 v even ok")
except Exception as e: print("h=0, v even:",repr(e))
