# room.py v w K : is K excluded for pair-covered hypergraphs? if not, ranges of the intersection counts.
import sys; T="../triples_lp"; sys.path.insert(0,T)
import numpy as np, highspy
from scipy.sparse import csc_matrix
from lp3 import LP, can
v,w,K=map(int,sys.argv[1:4]); M=LP(5,v,w,True); N=M.N
mg=M.dual(K)[0]; print(f"v={v} w={w} K={K} rows={len(M.R)} margin={mg:.3e}",flush=True)
if mg<-1e-8: print("  EXCLUDED (floating point)"); sys.exit()
A=M.R[:,2:]*K*K; lo=-(M.R[:,0]+M.R[:,1]*K); sc=np.maximum(np.abs(A).max(1),np.abs(lo)); sc[sc==0]=1; A=A/sc[:,None]; lo=lo/sc; hi=np.full(len(A),1e30)
E=[];b=[]
e=np.zeros(N); e[M.Nv(5)]=K; E.append(e); b.append(1.)
e=np.zeros(N)
for i in range(M.i0,6): e[M.Nv(i)]+=1
E.append(e); b.append(1.)
for i in range(M.i0,6):
    e=np.zeros(N)
    for t in M.ot:
        if t[0]+t[1]==i: e[M.id[can(t)]]+=1/K
    e[M.Nv(i)]-=1; E.append(e); b.append(0.)
A=np.vstack([A,E]); lo=np.r_[lo,b]; hi=np.r_[hi,b]; C=csc_matrix(A)
def opt(c):
    h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); lp=highspy.HighsLp(); lp.num_col_=N; lp.num_row_=len(A)
    lp.col_cost_=np.array(c,float); lp.col_lower_=np.zeros(N); lp.col_upper_=np.full(N,1e30); lp.row_lower_=lo; lp.row_upper_=hi
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data
    h.passModel(lp); h.run(); return h.getObjectiveValue(), h.modelStatusToString(h.getModelStatus())
def rng(name,wt):   # wt: weight on N_i, i<5 ; unordered pairs
    c=np.zeros(N)
    for i,x in wt.items():
        if i>=M.i0: c[M.Nv(i)]+=x*K*K/2
    a,s=opt(c); z,_=opt(-c); print(f"  {name}: {a:.2f} .. {-z:.2f} ({s})",flush=True)
for i in range(5): rng(f"pairs meeting in {i}",{i:1})
rng("sum C(d,2)",{1:1,2:2,3:3,4:4}); rng("sum C(codeg,2)",{2:1,3:3,4:6})
