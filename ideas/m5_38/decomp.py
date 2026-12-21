# where does the chain bound put its mass at the critical point?  compare with sharper pieces computed from triples/quadruples
import pickle, sys, numpy as np
from l4c import *
v,K=int(sys.argv[1]),37; P=pickle.load(open(f"g4/pool_{v}_37.pkl","rb")); T=[t for t in P["tags"] if isinstance(t,tuple)][-1][1]
M=LP4(v,K); m3=M3(M); C=chain2.Chain(m3,K); G=C.G; t=C.g; N1=T[C.i1]; n0=N1/(5*K); S=np.array([T[i] if i>=0 else 0 for i in C.S]); cb=S/(4*N1)
D2=sum(i*T[m3.Nv(i)] for i in range(m3.i0,6)); d0=5*K/v; q=t**4; r=(1-t)**4
V=v*(1-np.exp(d0*np.log1p(-q)))*(1-np.exp(d0*np.log1p(-r)))
Vn=5*K*q*(1-np.exp(n0*np.log1p(-r)))                      # union over e1 linear, concave over the f's with f&e1={w}
F1=5*K*r*(1-np.exp(n0*np.log1p(-q)))                      # one condition, by f
t1,t2=C.t1,C.t2; lam=np.stack([-np.log1p(-t2**(4-j)) for j in range(4)]); g=1-np.exp(-(lam*cb[:4,None]).sum(0))+cb[4]
C2=K*(1-np.exp(n0*np.log1p(-t1**4)))*np.minimum(g,1); byt=np.bincount(C.a,C2*C.w,G)*G        # ideal chain (upper factor Q1*g)
# exact S1-S2+S3 for the class of f at y, from quadruples (f,e1,e2,e3) through y
m4,i4=M.ot[4]; e2=np.zeros(G); e3=np.zeros(G)
for m,i in zip(m4,i4):
    if T[i]<1e-9: continue
    # mask bits: f=1,e1=2,e2=4,e3=8 ; all three meet f in the same single point y (mask 15 has size 1, nothing else meets f)
    if m[15]==1 and all(m[k]==0 for k in (3,5,7,9,11,13)):
        un=sum(m[k] for k in range(2,15) if k%2==0); 
        a,b,c=[frozenset(k for k in range(2,16,2) if k>>j&1 and m[k]) for j in (1,2,3)]
        if len({a,b,c})==3 or un>=6: e3+=T[i]*t**un/6*(1 if not any((m[2]+m[2|8]==0 and m[4]+m[4|8]==0, m[2]+m[2|4]==0 and m[8]+m[4|8]==0, m[4]+m[2|4]==0 and m[8]+m[2|8]==0)) else 0)
for m,i in zip(*M.ot[3]):
    if m[7]==1 and m[3]==0 and m[5]==0 and m[2]>0: e2+=T[i]*t**(m[2]+m[4]+m[6])/2
S1=N1*q; ex=(S1-e2+e3)/(5*K); ind=1-np.exp(n0*np.log1p(-q))
print(f"v={v} n0={n0:.2f} d={d0:.2f} profile c={np.round(cb,3)} total chain {C.row(T)[0]:.4f}")
print("t     V     Vn    F1    chain | min | first factor: independent, S1-S2+S3 with overlaps")
mn=np.minimum(np.minimum(V,Vn),np.minimum(F1,byt)); old=np.minimum(np.minimum(V,F1),byt)
for k in range(9,48,3): print(f"{t[k]:.2f} {V[k]:.3f} {Vn[k]:.3f} {F1[k]:.3f} {byt[k]:.3f} | {mn[k]:.3f} | {ind[k]:.4f} {ex[k]:.4f}")
print("ideal totals: old kinds",round(old.mean(),4)," with Vn",round(mn.mean(),4)," with Vn and exact first factor",round(np.minimum(np.minimum(V,Vn),np.minimum(F1,byt)*np.minimum(1,ex/ind)).mean(),4))
