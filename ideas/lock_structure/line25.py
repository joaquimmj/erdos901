#!/usr/bin/env python3
"""Same split L / U as split25.py, but the re-chosen set is m vertices of L lying on ONE edge f0 (NOTES.md, thm 5): in L two vertices
share only that edge, so the choices do not interact.  Every edge f0 of every class j=|f0&U| gives an inequality; averaged over the class it
is linear in (h_j, n_pi) once Phi=E[#mono] is fixed, so Phi is scanned.  Reports the largest value that all these inequalities allow for
min(best bound): < 1 means excluded (floating point).   Usage: line25.py [K] [h0 h1]"""
import sys, numpy as np, time
from scipy.optimize import linprog
from split25 import parts, pm, gain, comb, V
import split25
a_=[int(x) for x in sys.argv[1:]]; K=a_[0] if a_ else 37; split25.K=K
def law(h,a,pi,j):
    """(E|D'|/2, P(T mono s and D' strictly forces s)) ; D' = the five edges other than f0, T = trace of f0 (size j)"""
    r=list(pi); r.remove(j); st={}
    for i in range(j+1): st[i,0,(i==j)+2*(i==0)]=float(comb(j,i))
    for q_ in r:
        q=.5**(4-q_); ns={}
        for (u,D,t),p in st.items():
            for i in range(q_+1):
                w=p*comb(q_,i); pb=q*(i==q_); pr=q*(i==0)
                for s,x in ((1,pb),(-1,pr),(0,1-pb-pr)):
                    if x: ns[u+i,D+s,t]=ns.get((u+i,D+s,t),0)+w*x
        st=ns
    c=comb(h,a); return .5*sum(abs(D)*p for (u,D,t),p in st.items() if u==a)/c, sum(p for (u,D,t),p in st.items() if u==a and ((t&1 and D<0) or (t&2 and D>0)))/c
def setup(h,a):
    nL=V-h; ex=5*K*2-V*(V-1)//2; P=list(parts(h)); n=6+len(P)
    A=[[1]*6+[0]*len(P),list(range(6))+[0]*len(P),[comb(j,2) for j in range(6)]+[0]*len(P),[0]*6+[1]*len(P)]; b=[K,5*K-6*nL,comb(h,2)+ex,nL]
    for j in range(5): A.append([-(5-j)*(i==j) for i in range(6)]+[p.count(j) for p in P]); b.append(0)
    phi=np.array([pm(h,a,j,5-j) for j in range(6)]+[0.]*len(P)); two=phi-2*np.array([0]*6+[gain(h,a,p) for p in P])/nL
    for j in range(4): two[j]+=comb(5-j,2)*.5*pm(h,a,j,3-j)/comb(nL,2)
    rows=[]                                         # sum over f0 of class j of (bound - Phi) as a linear form
    for j in range(5):
        l=5-j; G=np.zeros((2,len(P)))
        for i,p in enumerate(P):
            if j in p: G[:,i]=np.array(law(h,a,p,j))*p.count(j)
        for m in range(1,l+1):
            r=np.zeros(n); r[j]=-pm(h,a,j,l); r[6:]=-m/l*G[0]+.5**(l-m)/l*G[1]; rows.append((j,m,r))
    bd=[(0,None if j<=h else 0) for j in range(5)]+[(0,comb(h,5))]+[(0,None)]*len(P); return np.array(A),np.array(b,float),phi,two,rows,bd
def best(h,a,step=.02):
    """max t : exists a profile with every bound >= t"""
    A,b,phi,two,rows,bd=setup(h,a); n=len(phi); o=np.zeros(n+1); o[n]=-1; t=-9; lo,hi=[ -linprog(s*phi,A_eq=A,b_eq=b,bounds=bd).fun*(-s) if 1 else 0 for s in (1,-1)]
    x0=lo
    while x0<hi+1e-9:
        x1=x0+step; best_t=1.0                      # Phi in [x0,x1]; test feasibility of all bounds >= 1 (relaxed with Phi=x1)
        U=[np.r_[phi,0],np.r_[-phi,0],np.r_[-two,0]]; ub=[x1,-x0,-1.]; sl=[0,0,1]
        for j,m,r in rows: c=r.copy(); c[j]+=x1-1; U.append(np.r_[-c,0]); ub.append(0)
        res=linprog(np.zeros(n+1),A_ub=np.array(U),b_ub=ub,A_eq=np.c_[A,np.zeros(len(A))],b_eq=b,bounds=bd+[(0,1)],method="highs")
        if res.status==0: return "OPEN  Phi~%.2f edges %s"%(x1,[float(round(z,1)) for z in res.x[:6]])
        x0=x1
    return "EXCLUDED (Phi range %.2f..%.2f)"%(lo,hi)
if __name__=="__main__":
    h0,h1=(a_+[4,20])[1:3] if len(a_)>=3 else (4,20)
    for h in range(h0,h1+1): t=time.time(); print("h=%d n6=%d K=%d"%(h,V-h,K),best(h,h//2),"%.0fs"%(time.time()-t),flush=True)
