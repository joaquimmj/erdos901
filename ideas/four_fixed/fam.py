"""Families of valid inequalities on ordered quadruples of distinct edges, assembled from gen.cpp (floating point, for the search).
p[t] = probability that a uniform ordered quadruple of distinct edges of H has unordered type t.  Own implementation; the families
c, b, pair, local are those of J. Aziz (manuscript of 14/12/2026, sections 3 and 4); D, D2, I2, Q3, Q4, X are products of cuts."""
import subprocess, os, itertools, math
from math import comb
import numpy as np, scipy.sparse as sp
from concurrent.futures import ThreadPoolExecutor
H=os.path.dirname(os.path.abspath(__file__)); TMP=os.environ.get("FF_TMP","/tmp/ff"); os.makedirs(TMP,exist_ok=True); n=5
def fall(a,b): return math.prod(a-i for i in range(b)) if b else 1
class Types:
    def __init__(s,v):
        f=f"{TMP}/ty{v}"; subprocess.run([H+"/gen","types",str(v),f],check=True); L=open(f).read().split("\n"); s.v=v; s.T=int(L[0]); s.ty=[tuple(map(int,l.split())) for l in L[1:s.T+1]]
        s.P=[None]*5; s.L=[None]*5; i=s.T+1; s.P[0]=sp.csr_matrix(np.ones((1,s.T)))
        for k in (1,2,3):
            _,_,a,b=L[i].split(); a,b=int(a),int(b); s.L[k]=[tuple(map(int,l.split())) for l in L[i+1:i+1+a]]; M=np.array([l.split() for l in L[i+1+a:i+1+a+b]],float); s.P[k]=sp.csr_matrix((M[:,2],(M[:,0].astype(int),M[:,1].astype(int))),shape=(a,s.T)); i+=1+a+b
        q=int(L[i].split()[1]); M=[l.split() for l in L[i+1:i+1+q]]; s.L[4]=[tuple(map(int,m[:15])) for m in M]; s.id4=np.array([int(m[15]) for m in M]); s.w4=np.array([float(m[16]) for m in M])
def run(ty,kind,R,C,sizes,spec,reps=None):
    """raw tensors, columns = quadruple types.  returns keys, and rows [key,T] or {(key,rep):[packed,T]} with the occupancy list"""
    name=f"{TMP}/{kind}{ty.v}_{R}{C}_{abs(hash((sizes,spec,reps)))}"; a=[H+"/gen",kind,str(ty.v),name,str(R),str(C),sizes,spec]+([";".join(reps)] if reps else [])
    subprocess.run(a,check=True); L=open(name+".txt").read().split("\n"); k,nk,nc,no=map(int,L[0].split()); B=np.fromfile(name+".bin"); os.remove(name+".bin"); os.remove(name+".txt")
    if kind=="rows": keys=[tuple(map(int,l.split())) for l in L[1:1+nk]]; M=B.reshape(nk,nc); return keys,(M if k==4 else M@ty.P[k])
    occ=[tuple(map(int,l.split())) for l in L[1:1+no]]; out={}; npk=no*(no+1)//2; p=0
    for l in L[1+no:1+no+nk]:
        a,b=l.split("|"); key=tuple(map(int,a.split()))
        for r,f in zip(reps,b.split()):
            if f=="1": M=B[p:p+npk*nc].reshape(npk,nc); p+=npk*nc; out[key,r]=M if k==4 else M@ty.P[k]
    assert p==len(B); return occ,out
def merge(specs):       # product of indicator specs carried by the same edge ("m1" and "m2" -> "m3", "m1" and "c2" -> "m1+c2")
    d={}
    for x in specs: d[x[0]]=d.get(x[0],0)|int(x[1])
    return "+".join(k+str(d[k]) for k in sorted(d,reverse=True))
def partitions(L):
    if not L: yield []; return
    for P in partitions(L[1:]):
        yield [[L[0]]]+P
        for i in range(len(P)): yield P[:i]+[[L[0]]+P[i]]+P[i+1:]
def expand(facs):
    """prod_i (A_i + sum_J m_i(J)) = sum over (indices kept as A, tuple of merged specs) ; J over distinct free edges"""
    out=[]
    for sub in itertools.product((0,1),repeat=len(facs)):
        A=[i for i in range(len(facs)) if not sub[i]]
        for P in partitions([i for i in range(len(facs)) if sub[i]]): out.append((A,tuple(sorted(merge([facs[i][0] for i in B]) for B in P))))
    return out
def ismono(occ,R,C,m,size):  # does an edge with occupancy occ (cells r*C+c) satisfy the spec m?  size = class sizes
    bit=int(m[1]); a=sum(x for j,x in enumerate(occ) if (j%C)&bit); return a in (0,n) if m[0]=="m" else a==sum(z for c,z in enumerate(size) if c&bit)
def flag2(ty,C,sizes,K):
    """blocks sum_S (sum_u z_u n_u)^2, n_u = number of ordered pairs of distinct edges in position u; scaled as the other blocks"""
    name=f"{TMP}/f{ty.v}_{abs(hash(sizes))}"; subprocess.run([H+"/gen","flag2",str(ty.v),name,str(C),sizes],check=True); fl=[tuple(map(int,l.split())) for l in open(name+".flags")]; m=len(fl); os.remove(name+".flags"); szs=sizes.split(";"); npk=m*(m+1)//2; out=[]
    Ms=[np.zeros((npk,ty.T)) for _ in szs]; cf={4:(K-2)*(K-3),3:4*(K-2),2:2}
    for k in (2,3,4):
        L=np.loadtxt(f"{name}.{k}.txt",dtype=int,skiprows=1,ndmin=2); nr,nc=map(int,open(f"{name}.{k}.txt").readline().split()); B=np.fromfile(f"{name}.{k}.bin").reshape(nr,nc); B=B if k==4 else B@ty.P[k]; os.remove(f"{name}.{k}.txt"); os.remove(f"{name}.{k}.bin")
        for o in range(len(szs)): q=L[:,0]==o; Ms[o][L[q,2]*(L[q,2]+1)//2+L[q,1]]+=cf[k]*B[q]
    a,b=tri(m); dg=np.where(a==b)[0]
    for o,M in enumerate(Ms):
        keep=np.abs(M[dg]).max(1); good=keep>1e-9*keep.max(); sc=1/np.sqrt(np.where(good,keep,1)); sel=good[a]&good[b]; out.append((("F2",szs[o],C),[fl[i] for i in range(m) if good[i]],sc[good],M[sel]*(sc[a]*sc[b])[sel][:,None]))
    return out
def tri(m): j,i=np.tril_indices(m); return i,j         # packed index order of gen: b*(b+1)/2+a, a<=b
class Fam:
    def __init__(s,v): s.v=v; s.ty=Types(v); s.raw={}; s.rows=[]; s.blks=[]; s.jobs=[]
    def need(s,*a):
        if a not in s.jobs: s.jobs.append(a)
    def compute(s,workers=4):
        J=[j for j in s.jobs if j not in s.raw]
        with ThreadPoolExecutor(workers) as ex:
            for j,r in zip(J,ex.map(lambda j: run(s.ty,*j),J)): s.raw[j]=r
    # ---- rows
    def addrows(s,tag,R,C,sizes,facs): s.rows.append((tag,R,C,sizes,facs)); [s.need("rows",R,C,sizes,",".join(sp) or "-") for _,sp in expand(facs)]
    def addblock(s,tag,R,C,sizes,facs,reps): s.blks.append((tag,R,C,sizes,facs,reps)); [s.need("block",R,C,sizes,",".join(sp) or "-",reps) for _,sp in expand(facs)]; [s.need("block",R,C,sizes,",".join(sp) or "-",("0000",)) for _,sp in expand(facs)]
    def getrows(s,K):
        for tag,R,C,sizes,facs in s.rows:
            E=expand(facs); raw=[s.raw["rows",R,C,sizes,",".join(sp) or "-"] for _,sp in E]; keys=raw[0][0]; NR=1<<R; szs=[tuple(map(int,z.split(','))) for z in sizes.split(';')]; tot=np.zeros((len(keys),s.ty.T)); A=np.zeros((len(facs),len(keys)))
            for i,(m,k) in enumerate(facs):
                for q,key in enumerate(keys):
                    c=np.array(key[1:]).reshape(NR-1,C); A[i,q]=sum(ismono(tuple(sum(c[r-1] for r in range(1,NR) if r>>e&1)),0,C,m,szs[key[0]]) for e in range(R))-k if R else -k
            for (I,spc),(ks,M) in zip(E,raw):
                ix={k:i for i,k in enumerate(ks)}; w=np.prod(A[I],axis=0) if I else np.ones(len(keys)); sel=np.array([ix.get(k,-1) for k in keys]); ok=sel>=0
                assert len(ks)==ok.sum(); tot[ok]+=(w[ok]*fall(K-R,len(spc)))[:,None]*M[sel[ok]]
            for q,key in enumerate(keys): yield (tag,sizes,tuple(facs))+key,tot[q]
    def getblocks(s,K):
        for tag,R,C,sizes,facs,reps in s.blks:
            E=expand(facs); get=lambda sp,rp: s.raw["block",R,C,sizes,",".join(sp) or "-",rp]; occ,base=get((),reps); no=len(occ); a,b=tri(no); NR=1<<R; szs=[tuple(map(int,z.split(","))) for z in sizes.split(";")]
            for (key,rep) in base:
                c=np.array((0,)*C+key[1:]).reshape(NR,C); d=c.copy(); d[0]=np.array(szs[key[0]])-c.sum(0); d=d.ravel(); r=[int(x) for x in rep]
                rt=[sum(ismono(tuple(sum(c[q] for q in range(1,NR) if q>>e&1)),0,C,m,szs[key[0]]) for e in range(R))-k for m,k in facs]; al=np.array([[ismono(o,R,C,m,szs[key[0]]) for o in occ] for m,_ in facs],float).reshape(len(facs),no)
                kap=np.array([math.prod(fall(o[j],r[j])*fall(int(d[j])-o[j],r[j]) for j in range(NR*C)) for o in occ],float)
                M=np.zeros((len(a),s.ty.T)); V=np.zeros((no,s.ty.T))
                for I,spc in E:
                    U=get(spc,reps)[1].get((key,rep)); U0=get(spc,("0000",))[1].get((key,"0000"))
                    w=np.ones(len(a)); w1=np.ones(no)
                    for i in I: w*=rt[i]+al[i][a]+al[i][b]; w1*=rt[i]+al[i]
                    if U is not None: M+=(w*fall(K-R-2,len(spc))*(K-R-1))[:,None]*U
                    if U0 is not None: V+=(w1*fall(K-R-1,len(spc)))[:,None]*margin(U0,a,b,no)
                dg=np.where(a==b)[0]; M[dg]+=kap[a[dg],None]*V[a[dg]]
                keep=np.abs(M[dg]).max(1); good=keep>1e-9*keep.max() if keep.max()>0 else keep>0
                if not good.any(): continue
                sc=1/np.sqrt(np.where(good,keep,1)); sel=good[a]&good[b]; yield (tag,sizes,tuple(facs),rep)+key,[occ[i] for i in range(no) if good[i]],sc[good],M[sel]*(sc[a]*sc[b])[sel][:,None]
def margin(U,a,b,no):      # sum_b U[a][b] for a packed symmetric tensor whose off-diagonal entry is (U_ab+U_ba)/2
    W=U; M=sp.csr_matrix((np.ones(len(a)),(a,np.arange(len(a)))),shape=(no,len(a))); off=np.where(a!=b)[0]; M2=sp.csr_matrix((np.ones(len(off)),(b[off],off)),shape=(no,len(a))); return M@W+M2@W
