# panel.py: "panel" blocks, X = E_pi [ B(pi) * N(pi) N(pi)^T ].   Idea: John Aziz, repository property-b-41, proof.md section 6 (there with one fixed weight vector; here the whole matrix, and centred versions).
#
# DEFINITION.  pi = uniformly random order of the v vertices.  Positions 1..s red, the next h free (free positions 0..h-1 in this order), the last t = v-s-h blue.
#   B(pi) = #{G : G in red} + #{G : G in blue} + #{ordered pairs (G,H): G&H={x}, x free, G-x red or earlier free, H-x blue or later free} - 1.
# B(pi) >= 0 for every pi when H is not 2-colourable:
# PROOF.  Colour the red zone red and the blue zone blue, then the free vertices from the LAST to the FIRST: x gets blue, unless some edge H containing x has H-x already entirely blue; then x gets red.
#   Suppose no edge lies in the red zone and none in the blue zone.  No edge ends up entirely blue: it would contain a free point, and its first free point x would have been made red.  The colouring is not proper, so some G is
#   entirely red; it contains a free point; let x be its last free point: G-x lies in red zone + earlier free.  x is red because of some H with H-x in blue zone + later free, all of H-x being blue; G is red, so G&H={x}.  Hence count >= 1.
# FEATURES.  Edge J has profile p = (a,mask): a = |J & red zone|, bit j of mask = "free position j is in J"; b = 5-a-popcount(mask) = |J & blue zone|.  N_p(pi) = sum over the edges J of profile p of u(J), where
#   kernel 0: u = 1;  1: u = 1_{J&red} - a/s on the red zone;  2: u = 1_{J&blue} - b/t on the blue zone;  3: tensor product of the vectors 1 and 2.
#   <u(J),u(J')> = k_red = |J&J'&red| - a a'/s,  k_blue = |J&J'&blue| - b b'/t,  or the product.  X[p,q] = E_pi[B(pi) <N_p,N_q>] is an average of nonnegative multiples of Gram matrices, so X is PSD.
# COEFFICIENTS.  X[p,q] = sum of c(type) T[type] over  4-types (E,F,G,H) with |G&H|=1, for each free position j of the common point x;  3-types (E,F,G) for G red, and for G blue;  2-types (E,F) for the constant -1.  c is the expectation of
#   1[E has profile p] 1[F has profile q] <u(E),u(F)> 1[event].  With m_r = number of vertices of region r (r = set of the edges containing the vertex) a word (r_0..r_{h-1}) = regions of the vertices at the free positions has probability
#   prod_k m'_{r_k} / (v-k)  (m' = what remains), and then k_r of the m'_r remaining vertices of region r are red, sum k_r = s, with probability prod_r C(m'_r,k_r) / C(v-h,s).  The event says, for a pivot at j: r_j contains G and H,
#   r_k does not contain H for k<j, nor G for k>j, k_r = m'_r if G in r, k_r = 0 if H in r;  for a red (blue) end: no r_k contains G and k_r = m'_r (k_r = 0) if G in r.  All numbers are rational; panel.cpp evaluates them in doubles.
# REVERSAL.  If s = t, reversing pi exchanges (a,mask) and p' = (b, reversed mask) and leaves B unchanged: X_2 is X_1 relabelled (omitted), and X_0, X_3 split into the blocks of the vectors e_p + e_p' (e_p if p=p') and e_p - e_p'.
# Block name: ("panel",h,s,kernel,sign), sign 0 when not split, else +1/-1.  Key = a<<h | mask, the smaller of p,p' when split.
import numpy as np, os, subprocess, hashlib
from psd2 import Psd2
class Panel(Psd2):
    """jobs: list of (h,s), s None = floor((v-h)/2).  cuts() is inherited."""
    def __init__(s,M,jobs=((2,None),(3,None),(4,None)),kernels=(0,1,2,3),thr=3):
        s.M=M; s.blk=[]; v=M.v; ty=np.concatenate([np.c_[np.full(len(i),r),np.pad(np.asarray(m),((0,0),(0,16-np.shape(m)[1]))),i] for r,(m,i) in M.ot.items() if r>1]).astype(np.int32).tobytes(); tag=hashlib.md5(ty).hexdigest()[:10]
        jobs=[(h,(v-h)//2 if q is None else q) for h,q in jobs]; fn={j:f"g4/panel_{v}_{j[0]}_{j[1]}_{tag}.bin" for j in jobs}; tmp=lambda f: f+f".{os.getpid()}"; todo=[j for j in jobs if not os.path.exists(fn[j])]
        for q in range(0,len(todo),thr):
            ps=[(subprocess.Popen(["./panel",str(v),str(j[1]),str(j[0]),str(M.N),tmp(fn[j])],stdin=subprocess.PIPE),fn[j]) for j in todo[q:q+thr]]
            for p,_ in ps: p.stdin.write(ty); p.stdin.close()
            for p,f in ps: assert p.wait()==0; os.rename(tmp(f),f)
        dt=np.dtype([("p","i4"),("q","i4"),("i","i4"),("z","i4"),("c","f8")])
        for h,q in jobs:
            with open(fn[h,q],"rb") as f: D=[np.fromfile(f,dt,int(np.fromfile(f,"i8",1)[0])) for _ in range(4)]
            for k in kernels:
                d=D[k]; p,r,i,c=d["p"],d["q"],d["i"],d["c"]
                if not len(d) or (2*q+h==v and k==2): continue
                if 2*q+h!=v or k==1: s.block(("panel",h,q,k,0),p,r,c,i); continue
                rev=lambda p: (5-(p>>h)-np.array([bin(x).count("1") for x in range(1<<h)])[p&(1<<h)-1])<<h|np.array([int(bin(x+(1<<h))[:2:-1],2) for x in range(1<<h)])[p&(1<<h)-1]
                for sg in (1,-1):
                    a,b=rev(p),rev(r); w=c*np.where(a<p,sg,1)*np.where(b<r,sg,1)*(((a!=p)&(b!=r)) if sg<0 else 1); A,B=np.minimum(a,p),np.minimum(b,r); u,j=np.unique((np.minimum(A,B).astype(np.int64)<<40)|(np.maximum(A,B).astype(np.int64)<<20)|i,return_inverse=True)
                    w=np.bincount(j,w); ok=np.abs(w)>1e-13; u,w=u[ok],w[ok]; s.block(("panel",h,q,k,sg),u>>40,(u>>20)&0xfffff,w,(u&0xfffff).astype(np.int32))
    @staticmethod
    def matrix(b,T): n=len(b[1]); X=np.bincount(b[2]*n+b[3],b[4]*T[b[5]],n*n).reshape(n,n); return (X+X.T)/2
