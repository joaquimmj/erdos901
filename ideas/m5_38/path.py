# path.py: "path rows". Two edges E,F with |E&F|=i are placed (i=5: E=F), cells = 0 neither, 1 E only, 2 F only, 3 both; labels uniformly permuted inside each cell.
# First b[c] positions of cell c are permanently red, then the free vertices in the order of `word` (cell indices), the rest is permanently blue.
# For non-2-colourable H and every order: #edges in red + #edges in blue + #{(A,B): A&B={x}, x free, A-x red or earlier, B-x blue or later} >= 1.
# Idea: John Aziz, repository property-b-41, proof.md section 5 (after Ferber-Shapira, Claim 2.1). Row = sum over ordered pairs (E,F) of (average count - 1), a linear form in T.
import numpy as np
def ff(a,k):                                             # falling factorial, elementwise; 0 as soon as 0 <= a < k
    r=np.ones(np.broadcast(a,k).shape)
    for j in range(np.max(k,initial=0)): r=np.where(j<k,r*(a-j),r)
    return r
class Path:
    def __init__(s,M):
        s.M=M; s.blk={}; two=lambda m: m[:,3]+m[:,7]+m[:,11]+m[:,15]; m2,i2=M.ot[2]; m3,i3=M.ot[3]; m4,i4=M.ot[4]; m2,m3,m4=(m.astype(int) for m in (m2,m3,m4)); piv=m4[:,12:].sum(1)==1
        for i in range(6):
            D=np.array([M.v-10+i,5-i,5-i,i]); n2,n3,n4=two(m2)==i,two(m3)==i,(two(m4)==i)&piv
            if D[0]<0 or not n2.any(): continue
            y=np.stack(np.meshgrid(*[np.arange(d+1) for d in D],indexing="ij"),-1).reshape(-1,4); g,a,b,c=m3[n3,4:8],m4[n4,4:8],m4[n4,8:12],m4[n4,12:16]; d=D-c
            red=np.ones((len(y),len(g))); blue=red.copy(); W=np.ones((len(y),len(a)))/D[c.argmax(1)]    # 1/D: the common point sits exactly at the free position
            for r in range(4):
                z=y[:,r,None]; q=ff(D[r],g[:,r]); red*=ff(z,g[:,r])/q; blue*=ff(D[r]-z,g[:,r])/q; W*=ff(z,a[:,r])*ff(np.maximum(d[:,r]-z,0),b[:,r])/ff(d[:,r],a[:,r]+b[:,r])
            q=c.argmax(1); W[y[:,q]>=D[q]]=0; assert len(set(i2[n2]))==1       # no step from a full cell
            s.blk[i]=dict(D=D,y=y,red=red,blue=blue,i3=i3[n3],W=W,i4=i4[n4],q=q,pair=i2[n2][0],st=np.array([(D[r+1:]+1).prod() for r in range(4)]))
    def costs(s,i,T):
        """red end cost [state], blue end cost [state], step cost [cell,state]: average counts summed over the ordered pairs (E,F)"""
        B=s.blk[i]; t=T[B["i4"]]; return B["red"]@T[B["i3"]],B["blue"]@T[B["i3"]],np.stack([B["W"][:,B["q"]==q]@t[B["q"]==q] for q in range(4)])
    def row(s,i,b,word):
        B=s.blk[i]; r=np.zeros(s.M.N); y=np.array(b); D=B["D"]; assert len(y)==4 and (0<=y).all() and (y<=D).all(); w=np.zeros(len(B["i4"])); e=B["red"][y@B["st"]].copy()
        for q in word: assert 0<=q<4 and y[q]<D[q]; j=B["q"]==q; w[j]+=B["W"][y@B["st"],j]; y[q]+=1
        np.add.at(r,B["i4"],w); np.add.at(r,B["i3"],e+B["blue"][y@B["st"]]); r[B["pair"]]-=1; return r
    def best(s,i,T):
        """[(value,b,word)], value = least average count, summed over the pairs, over all paths ending at |red|+|free| = L, for each L; increasing values"""
        B=s.blk[i]; red,blue,C=s.costs(i,T); y,st,D=B["y"],B["st"],B["D"]; f=red.copy(); bk=np.full(len(y),-1)
        for k in range(len(y)):                          # predecessors have a smaller index
            for q in range(4):
                if y[k,q]:
                    z=f[k-st[q]]+C[q,k-st[q]]
                    if z<f[k]: f[k]=z; bk[k]=q
        tot=f+blue; L=y.sum(1); out=[]
        for l in range(L.max()+1):
            j=np.nonzero(L==l)[0]; k=int(j[tot[j].argmin()]); val=tot[k]; w=[]
            while bk[k]>=0: w.append(int(bk[k])); k-=st[bk[k]]
            out.append((val,tuple(int(q) for q in y[k]),tuple(w[::-1])))
        return sorted(out,key=lambda o:o[0])
    def cuts(s,T,tol=1e-7,per=6):
        """[(row,("path",i),(i,b,word))], row.T >= 0 for every non-2-colourable H; kept if row.T < -tol*max|row*M.col|; at most `per` for each i, the most violated one first"""
        out=[]
        for i in s.blk:
            seen=set()
            for val,b,w in s.best(i,T):
                if val>=T[s.blk[i]["pair"]] or len(seen)>=per: break
                r=s.row(i,b,w); key=tuple(np.round(r,9))   # the colour reversed path gives the same row
                if key not in seen and r@T<-tol*np.abs(r*s.M.col).max(): seen.add(key); out.append((r,("path",i),(i,b,w)))
        return out
