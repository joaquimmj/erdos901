"""Quadruple method: types, linear rows, moment matrices, greedy-order rows.  K may be any real number.
A quadruple type is g[1..15] (sizes of the regions of four distinct 5-edges, bit i of the index = membership in edge i),
canonical = lexicographically largest of its 24 permutations.  y[k] = probability of type k for four random distinct edges.
A row r (length = number of types) means r.y >= 0; a block M (types,N,N) means sum_k y[k] M[k] is positive semidefinite."""
import numpy as np, ctypes as ct, itertools as it, math, os, subprocess, sys
here=os.path.dirname(os.path.abspath(__file__)); so=here+"/libfour.so"
if not os.path.exists(so) or os.path.getmtime(so)<os.path.getmtime(here+"/four.cpp"): subprocess.check_call(["g++","-O3","-march=native","-w","-shared","-fPIC",here+"/four.cpp","-o",so])
L=ct.CDLL(so); L.kernel.restype=ct.c_double; D_=ct.c_double
P=lambda a: a.ctypes.data_as(ct.c_void_p)
I32=lambda a: np.ascontiguousarray(a,dtype=np.int32)
def occ(D,s):
    """vectors 0<=x<=D with sum s, lexicographic"""
    if len(D)==1: return [(s,)] if 0<=s<=D[0] else []
    return [(x,)+r for x in range(max(0,s-sum(D[1:])),min(D[0],s)+1) for r in occ(D[1:],s-x)]
def ccells(n,t):
    i,j,k,h=t; return (n-15+i+j+k-h,5-i-j+h,5-i-k+h,i-h,5-j-k+h,j-h,k-h,h)
PM=np.array([[sum(((m>>v)&1)<<j for j,v in enumerate(p)) for m in range(16)] for p in it.permutations(range(4))])
class Orders:
    """all ordered patterns, grouped by type"""
    def __init__(s,n):
        s.n=n; pat=[]
        for t in it.product(range(5),repeat=4):
            c=ccells(n,t)
            if min(c)<0: continue
            for a in occ(c,5):
                if any(sum(a[r] for r in range(8) if r&v)==5 for v in(1,2,4)): continue
                pat.append(tuple(x-y for x,y in zip(c,a))+a)
        G=np.array(pat,dtype=np.int64); base=np.array([6**(15-j) if j else 0 for j in range(16)],dtype=np.int64)      # g[1] most significant
        code=np.stack([G[:,p]@base for p in PM]); can=code.max(0); u,first,typ,cnt=np.unique(can,return_index=True,return_inverse=True,return_counts=True)
        best=code[:,first].argmax(0); s.types=np.stack([G[f][PM[b]] for f,b in zip(first,best)])[:,1:]; s.nt=len(u)
        s.pat=G.astype(np.int8); s.typ=typ.astype(np.int32); s.wt=1./cnt[typ]; s.np=len(G)
        s.cell=(s.pat[:,:8]+s.pat[:,8:]); s.a=s.pat[:,8:]
        s.tri=[t for t in it.product(range(5),repeat=4) if t[0]<=t[1]<=t[2] and t[3]<=t[0] and min(ccells(n,t))>=0]; assert len(s.tri)==44
class Lin:
    """linear rows sharing the same support cols"""
    def __init__(s,cols,R,keyf,mx=None): s.cols,s.R,s.keyf,s.mx=cols,R,keyf,np.ones(len(R)) if mx is None else mx      # R = true row / mx
class Block:
    def __init__(s,tag,cols,T,mult=1.): s.tag,s.cols,s.T,s.mult=tag,cols,T,mult      # T = true matrix / mult ; index order as in proof.md
def reg(T): return (T+T.transpose(0,2,1))/2
def dmin(n): return -((1-n)//4)
def triple_rows(O,K,sizes=None,cover=None):
    """families c, b, point, both : rows for ordered triples with cells ccells(tri)"""
    n=O.n; cover=n>=22 if cover is None else cover; out=[]; sizes=sizes or range(5,n//2+1); Lm=dmin(n)
    for ti,t in enumerate(O.tri):
        c=np.array(ccells(n,t)); I=np.where((O.cell==c).all(1))[0]; A=O.a[I].astype(np.int32); cols,ix=np.unique(O.typ[I],return_inverse=True); w=O.wt[I]
        agg=np.zeros((len(I),len(cols))); agg[np.arange(len(I)),ix]=w; R=[]; keys=[]
        B=np.array([b for s in sizes for b in occ(tuple(c),s)],dtype=np.int32); inE=[[r for r in range(8) if r&v] for v in(1,2,4)]
        m=np.ones(len(B),bool)
        for q in inE: x=B[:,q].sum(1); m&=(x>0)&(x<5)
        B=B[m]; o=np.zeros((len(B),len(I))); L.crow(P(I32(c)),len(I),P(I32(A)),len(B),P(I32(B)),D_(K),P(o)); R.append(o@agg); keys.append(('c',ti,B))
        V=np.unique(A,axis=0); W=np.array([math.prod(math.comb(int(x),int(y)) for x,y in zip(c,v)) for v in V]); V=V[W<K-3]; W=W[W<K-3]
        if len(V): R.append(np.array([1-(K-3)*(A==v).all(1)/x for v,x in zip(V,W)])@agg); keys.append(('b',ti,V))
        if cover:
            pc=[bin(r).count('1') for r in range(8)]
            p=[(r,) for r in range(8) if c[r]]; R.append(np.array([(K-3)*A[:,r]/c[r]-(Lm-pc[r]) for r, in p])@agg); keys.append(('point',ti,np.array(p)))
            p=[(i,j) for i in range(8) for j in range(i,8) if i&j==0 and c[i]*(c[j]-(i==j))>0]
            R.append(np.array([(K-3)*A[:,i]*(A[:,j]-(i==j))/(c[i]*(c[j]-(i==j)))-1 for i,j in p])@agg); keys.append(('both',ti,np.array(p)))
        R=np.vstack(R); fl=[(k[0],k[1],tuple(map(int,b))) for k in keys for b in k[2]]
        mx=np.abs(R).max(1); g=(R.min(1)<-1e-12*mx); mx=mx[g]; R=R[g]/mx[:,None]; fl=[(a,b,*c) for (a,b,c),x in zip(fl,g) if x]
        # exact duplicates (colour classes seen twice) are dropped
        _,u=np.unique(np.round(R,12),axis=0,return_index=True); out.append(Lin(cols,R[u],[fl[x] for x in u],mx[u]))
    return out
KT=None
def ktab():
    global KT
    if KT is None: KT=np.array([[[[[L.kernel(r,d,x,y,t) for t in range(6)] for y in range(6)] for x in range(6)] for r in range(6)] for d in range(41)])
    return KT
def pair_blocks(O,K,orders=None):
    """squares rooted at (E,F): family pair (sum of orders <=1) and higher.  cells (both,E,F,neither)"""
    n=O.n; g=O.pat.astype(int); I=g[:,3]+g[:,7]+g[:,11]+g[:,15]; kt=ktab(); out=[]
    for i in range(5):
        S=np.where(I==i)[0]; q=g[S]; o=[3,1,2,0]; Z=q[:,12:][:,o]; X=q[:,4:8][:,o]+Z; Y=q[:,8:12][:,o]+Z; D=(i,5-i,5-i,n-10+i); cols,ix=np.unique(O.typ[S],return_inverse=True); w=O.wt[S]; nc=len(cols)
        occs=[x for x in occ(D,5) if x not in((i,5-i,0,0),(i,0,5-i,0))]
        for r in it.product(*(range(min(d//2,5)+1) for d in D)):
            if sum(r)>5 or orders and sum(r)>orders: continue
            G=[x for x in occs if all(min(a,d-a)>=u for a,d,u in zip(x,D,r))]
            if not G: continue
            N=len(G); mp=np.full(6**4,-1); mp[[((x[0]*6+x[1])*6+x[2])*6+x[3] for x in G]]=range(N); cx=mp[((X[:,0]*6+X[:,1])*6+X[:,2])*6+X[:,3]]; cy=mp[((Y[:,0]*6+Y[:,1])*6+Y[:,2])*6+Y[:,3]]
            kd=np.ones(len(S)); kc=np.ones(len(S))
            for t in range(4):
                if r[t]: kd=kd*kt[D[t],r[t],X[:,t],X[:,t],X[:,t]]; kc=kc*kt[D[t],r[t],X[:,t],Y[:,t],Z[:,t]]
            T=np.zeros(nc*N*N); a=cx>=0; np.add.at(T,ix[a]*N*N+cx[a]*N+cx[a],(w*kd)[a]); b=a&(cy>=0); np.add.at(T,ix[b]*N*N+cx[b]*N+cy[b],(K-3)*(w*kc)[b])
            s=sum(r); mult=math.prod(d*(d-1) for d,u in zip(D,r) if u) if s==1 else 1.
            out.append(Block(('pair' if s<=1 else 'higher',i,*r),cols,reg(T.reshape(nc,N,N)),mult))
    return out
def rooted(O,K,mode,s,l,blocks):
    """blocks: list of (tag,e,r(4),index list of occupancies) ; see four.cpp"""
    n=O.n; nb=len(blocks); rm=np.full((nb,216),-1,dtype=np.int32); bn=[]
    for q,(tag,e,r,ix) in enumerate(blocks):
        for j,x in enumerate(ix): rm[q,(x[0]*6+x[1])*6+x[2] if mode<=1 else x]=j
        bn.append(len(ix))
    T=[np.zeros((O.nt,N,N)) for N in bn]; ptr=(ct.c_void_p*max(nb,1))(*[t.ctypes.data for t in T])
    L.rooted(mode,O.n,s,D_(K),D_(l),O.np,P(O.pat),P(O.typ),P(O.wt),nb,P(I32([b[1] for b in blocks])),P(I32([b[2] for b in blocks])),P(rm),P(I32(bn)),ptr)
    out=[]
    for (tag,e,r,ix),t in zip(blocks,T):
        a=np.abs(t).max((1,2)); c=np.where(a>1e-13*max(a.max(),1e-300))[0]
        if len(c): out.append(Block(tag,c,reg(t[c]),1.))
    return out
def edge_blocks(O,K,mode,s,roots,maxr):
    """modes 0 (local, v*, lr) and 1 (guest, gr) : rooted at an edge E and a set S, |E&S|=e"""
    n=O.n; bl=[]
    for e in roots:
        D=(e,5-e,s-e,n-5-s+e)
        if min(D)<0: continue
        occs=[x for x in occ(D,5) if x!=(e,5-e,0,0)]
        for r in it.product(*(range(min(d//2,5)+1) for d in D)):
            if sum(r)>maxr: continue
            G=[x for x in occs if all(min(a,d-a)>=u for a,d,u in zip(x,D,r))]
            if G: bl.append((('lr' if mode==0 else 'gr',s,e,*r),e,r,G))
    return rooted(O,K,mode,s,1. if mode==0 or s==2 else float(dmin(n)),bl)
def set_blocks(O,K,mode,s,l,maxr):
    """modes 2..5 : rooted at a set S only.  tag (or|os|oq|op , s, l, r0, r1)"""
    n=O.n; bl=[]
    for r in it.product(range(min(s//2,5)+1),range(min((n-s)//2,5)+1)):
        if sum(r)>maxr: continue
        G=[e for e in range(6) if e<=s and 5-e<=n-s and min(e,s-e)>=r[0] and min(5-e,n-s-5+e)>=r[1]]
        if G: bl.append(((('or','os','oq','op')[mode-2],s,int(l),*r),0,(*r,0,0),G))
    return rooted(O,K,mode,s,float(l),bl)
class Paths:
    """greedy orders with fixed (E,F), |E&F|=i ; cells (neither,E,F,both)"""
    def __init__(s,O,K,i):
        n=O.n; s.i=i; s.n=n; s.D=D=(n-10+i,5-i,5-i,i); g=O.pat; I=g[:,3]+g[:,7]+g[:,11]+g[:,15]; s.cols=np.unique(O.typ[I==i]); col=np.full(O.nt,-1); col[s.cols]=range(len(s.cols)); nc=len(s.cols)
        s.mk=np.array(list(it.product(*(range(d+1) for d in D))),dtype=np.int32); nm=len(s.mk); s.nm=nm; s.end=np.zeros((nm,nc)); s.step=np.zeros((4,nm,nc)); s.mass=np.zeros(nc)
        L.path(n,D_(K),i,O.np,P(O.pat),P(O.typ),P(O.wt),P(I32(col)),nc,nm,P(s.mk),P(s.end),P(s.step),P(s.mass)); s.rad=((D[1]+1)*(D[2]+1)*(D[3]+1),(D[2]+1)*(D[3]+1),D[3]+1,1); s.lv=[np.where(s.mk.sum(1)==t)[0] for t in range(n+1)]
    def row(s,b,word):
        k=int(np.dot(b,s.rad)); r=s.end[k]-s.mass; r=r.copy()
        for q in word: r+=s.step[q][k]; k+=s.rad[q]
        return r+s.end[s.nm-1-k]
    def separate(s,y,tol,cap):
        """shortest paths: for every state the best path through it ; returns (best value, distinct keys with value < tol, worst first)"""
        x=y[s.cols]; E=s.end@x; S=s.step@x; m=s.mass@x; V=E.copy(); fr=np.full(s.nm,-1); W=E[::-1].copy(); to=np.full(s.nm,-1); inf=1e9
        for lv in s.lv[1:]:
            for q in range(4):
                u=lv[s.mk[lv,q]>0]; p=u-s.rad[q]; c=V[p]+S[q][p]; g=c<V[u]-1e-15; V[u[g]]=c[g]; fr[u[g]]=q
        for lv in s.lv[-2::-1]:
            for q in range(4):
                u=lv[s.mk[lv,q]<s.D[q]]; p=u+s.rad[q]; c=W[p]+S[q][u]; g=c<W[u]-1e-15; W[u[g]]=c[g]; to[u[g]]=q
        T=V+W-m; best=T.min(); out={}
        for k in np.argsort(T):
            if T[k]>=tol or len(out)>=cap: break
            a=k; w=[]
            while fr[a]>=0: w.append(int(fr[a])); a-=s.rad[fr[a]]
            b=a; w.reverse(); a=k
            while to[a]>=0: w.append(int(to[a])); a+=s.rad[to[a]]
            out[('path',s.i,*map(int,s.mk[b]),*w)]=T[k]
        return best,list(out)
def panel_block(O,K,paths,s,h):
    n=O.n; ix=[(a,b) for a in range(6) for b in range(1<<h) if 0<=5-a-bin(b).count('1')<=n-s-h and a<=s]; N=len(ix); z=np.full(6<<h,-1,dtype=np.int32)
    for j,(a,b) in enumerate(ix): z[a*(1<<h)+b]=j
    T=np.zeros((O.nt,N,N))
    for p in paths:
        t=np.zeros((len(p.cols),N,N)); L.panel(n,s,h,D_(K),p.i,len(p.cols),p.nm,P(np.arange(p.nm,dtype=np.int32)),P(p.end),P(p.step),P(p.mass),P(z),N,P(t)); T[p.cols]+=t
    return Block(('panel',s,h),np.arange(O.nt),reg(T))
def int_rows(O,K,mode,sizes,ks,raw=False):
    """(R-k)(R-k-1)>=0 averaged over the sets S with counts b in the cells (neither,E,F,both) of a pair (E,F)"""
    n=O.n; out=[]; g=O.pat; I=g[:,3]+g[:,7]+g[:,11]+g[:,15]
    for i in range(5):
        D=(n-10+i,5-i,5-i,i); cols=np.unique(O.typ[I==i]); col=np.full(O.nt,-1); col[cols]=range(len(cols)); B=[(b,k) for s in sizes for b in occ(D,s) for k in ks]; bb=np.array([b for b,k in B]); kk=np.array([k for b,k in B]); R=np.zeros((len(B),len(cols)))
        L.introw(mode,n,D_(K),i,O.np,P(O.pat),P(O.typ),P(O.wt),P(I32(col)),len(cols),len(B),P(I32(bb)),P(I32(kk)),P(R)); mx=np.abs(R).max(1); m=(R.min(1)<-1e-12*mx)&(mx>1e-12)
        if raw: m[:]=True; mx[:]=1
        out.append(Lin(cols,R[m]/mx[m,None],[(('im','ip')[mode],i,int(k),*b) for (b,k),u in zip(B,m) if u],mx[m]))
    return out
