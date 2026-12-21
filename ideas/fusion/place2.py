"""Moments of local statistics of a random order, linear in the rooted triple counts, with the root at ANY fixed position p (0..v-1).
Same kinds of edges as ../local_ineq/local.py (that file only allows the root first or last).  Special positions s_0<s_1(<s_2):
  G first at s_0, second at s_1 (third at s_2) ; A last at s_0 ; B first at s_0 ; I contains s_0 ; L last at s_1 ;
  M last at s_1 and avoids s_0 ; P last at s_2 and avoids s_0, s_1."""
import os, subprocess, hashlib, numpy as np
from xlp import can
H=os.path.dirname(os.path.abspath(__file__)); CACHE=os.environ.get("FCACHE",H+"/cache")
def spec(kind,k):
    allz=(1<<(k+1))-1                                # (must, mustnot, zones allowed for the other vertices)
    if k==1: return {"G":(1,0,2),"A":(1,0,1),"B":(1,0,2),"I":(1,0,3)}[kind]
    if k==2: return {"G":(3,0,4),"A":(1,2,1),"B":(1,0,6),"I":(1,0,7),"L":(2,0,3),"M":(2,1,3)}[kind]
    return {"G":(7,0,8),"A":(1,6,1),"B":(1,0,14),"I":(1,0,15),"L":(2,4,3),"M":(2,5,3),"P":(4,3,7)}[kind]
def filt(t,f,n):
    m,a,b,c,d=t; mb=(m>>2&1,m>>1&1,m&1)
    if f=="all": return True
    if f=="gee": return mb[1]==mb[2] and b==0 and c==0 and d==n-mb[2]-a
    return mb[0]==mb[1]==mb[2] and b==c==d==0 and a==n-mb[0]
class Place:
    """run(queries): query = (special positions, three kinds, filter 'ggg' e1=e2=e3 | 'gee' e2=e3 | 'all'); returns rows of length N+1"""
    def __init__(s,M,p): s.n,s.W,s.N=M.n,M.W,M.N; s.p=p; s.ot=list(M.ot); s.ix=np.array([M.id[can(t)] for t in s.ot]); s.msk={f:np.array([filt(t,f,s.n) for t in s.ot]) for f in("ggg","gee","all")}
    def run(s,qs):
        key=hashlib.md5(repr((s.n,s.W,s.p,s.ot,qs)).encode()).hexdigest(); fn=os.path.join(CACHE,key+".npy")
        if os.path.exists(fn): return np.load(fn)
        v=s.W+1; L=["%d %d %d"%(s.n,s.W,len(s.ot))]+["%d %d %d %d %d"%t for t in s.ot]+[str(len(qs))]
        for sp,ks,f in qs:
            k=len(sp); b=[-1]+list(sp)+[v]; cap=[b[z+1]-b[z]-1 for z in range(k+1)]; rs=sp.index(s.p) if s.p in sp else -1; rz=-1
            if rs<0: rz=sum(x<s.p for x in sp); cap[rz]-=1
            L.append("%d %d %d %s %s"%(k,rs,rz," ".join(map(str,cap))," ".join("%d %d %d"%spec(c,k) for c in ks)))
        out=subprocess.run([H+"/place2"],input="\n".join(L).encode(),capture_output=True,check=True).stdout
        P=np.frombuffer(out).reshape(len(qs),len(s.ot)); R=np.zeros((len(qs),s.N+1))
        for j,(sp,ks,f) in enumerate(qs): m=s.msk[f]; np.add.at(R[j],1+s.ix[m],P[j,m])
        os.makedirs(CACHE,exist_ok=True); np.save(fn+".%d.npy"%os.getpid(),R); os.replace(fn+".%d.npy"%os.getpid(),fn); return R
