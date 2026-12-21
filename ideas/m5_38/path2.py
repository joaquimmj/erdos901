# path2.py: "two-blocker path rows".
# DEFINITION.  nE=1: an edge E is placed, cell 0 = V\E (v-5 points), cell 1 = E (5 points).  nE=0: cell 0 = V, cell 1 empty.  D = cell sizes.  Inside each cell the
# vertices are in uniformly random order (positions 0,1,..).  Positions < b[c] of cell c: permanently red.  Then the free vertices, in the order of `word`: letter c = the next
# position of cell c.  z[c] = b[c] + number of letters c; positions >= z[c]: permanently blue.
# VALIDITY.  Greedy: go through the free vertices, colour red unless this completes a red edge.  H is not 2-colourable, so some edge is monochromatic at the end.  A red one
# is inside permanent red (a free vertex never completes one).  A blue one, B, is inside permanent blue, or has free vertices, and then EVERY free x in B has a blocker: an
# edge A with A&B={x} and A-x inside {permanent red or earlier than x} (A-x is red, B is blue).  N_x(B) = number of blockers of x.  So, for EVERY order,
#   1 <= #{edges in permanent red} + #{edges in permanent blue} + sum of cost(B) over the edges B with at least one free and no permanently red vertex,
# where cost(B) is ANY of the following numbers: each is >= 0, and >= 1 if every free vertex of B has a blocker:
#   Q_x = N_x - N_x(N_x-1)/cap (x free in B),  P_xy = N_x*N_y (x before y, both free in B),  1.
# Q_x: cap is an upper bound of N_x; n-n(n-1)/cap is concave in n and is 0, 1, 1 at n=0, 1, cap.  If p positions are red-available before x (permanently red or free, not in B), the sets
# A-x are different 4-subsets of p points: N_x <= C(p,4).  Also no edge through another vertex of B is a blocker of x: N_x <= K-dmin.  cap = min(C(p,4),K-dmin), dmin=ceil((v-1)/4).
# The number used may depend on everything we know of the position of B: its pattern (F,h), F = set of the steps of the word that hold a vertex of B (1<=|F|<=5),
# h = number of permanently blue vertices of B in cell 1 (then 5-|F|-h are permanently blue in cell 0).  Special cases: x,y = the first two, or the first and the last, free
# vertex of B.  (alpha N_x+beta N_y+gamma N_x N_y with non-negative integers, alpha+beta+gamma>=1, is at least one of the three; Q_x<=N_x.)
# ROW = sum over E of (average of the right side - 1)   [nE=0: no sum], linear in T; constant -T[ONE], resp. -T[ONE]/K.   row.T >= 0.
# FORMULA.  ff(a,k)=a(a-1)..(a-k+1), 0 if a<k.  Products are over the cells r=0,1.
#   red + blue: sum over ordered pairs (E,B): prod [ff(b_r,f_r)] / ff(D_r,f_r) + prod [ff(D_r-z_r,f_r)] / ff(D_r,f_r),   f_r=|B & cell r|.
#   For a pattern (F,h) let F_r = number of steps of F in cell r, blue_1=h, blue_0=5-|F|-h; for a step s in F with cell q(s): free_r(s) = b_r + number of steps before s in cell r that
#   are NOT in F (= positions that A-x can use); d_r(s)=[q(s)=r].
#   N_x, x at step s: sum over ordered triples (E,B,A), A&B={x}, x in cell q(s), n_r=|(B-x)&r| = F_r-d_r(s)+blue_r, a_r=|(A-x)&r|, of
#        prod  ff(n_r,F_r-d_r(s)) ff(D_r-z_r,blue_r) ff(free_r(s),a_r) / ff(D_r, n_r+a_r+d_r(s)).
#   N_x(N_x-1): the same with ordered quadruples (E,B,A,A'), A!=A', A&B=A'&B={x}, and a_r=|((A|A')-x)&r|.      p = free_0(s)+free_1(s).
#   1: sum over ordered pairs (E,B), f_r=|B & cell r| = F_r+blue_r, of prod ff(f_r,F_r) ff(D_r-z_r,blue_r) / ff(D_r,f_r).
#   N_x N_y, x at step s, y at step t>s: sum over ordered quadruples (E,B,A,A'), A&B={x}, A'&B={y}, x!=y, x in cell q(s), y in cell q(t), n_r=|(B-x-y)&r| = F_r-d_r(s)-d_r(t)+blue_r,
#        a_r=|(A-x)&r|, a'_r=|(A'-y-A)&r|, of
#        prod  ff(n_r,F_r-d_r(s)-d_r(t)) ff(D_r-z_r,blue_r) ff(free_r(s),a_r) ff(free_r(t)-a_r,a'_r) / ff(D_r, n_r+a_r+a'_r+d_r(s)+d_r(t)).
#   (first factor: which vertices of B sit at the other steps of F; then positions of the other permanently blue vertices, of A-x, of A'-y-A.)   For nE=0 drop E (everything in cell 0).
# ROW API: params = (nE, b, word, ch).  ch = hexadecimal digits, one for each pattern in the order |F|=1..5, F lexicographic, h=0..5-|F| : k<|F| means Q_x with x = k-th vertex of F,
# k = |F|+i means N_x N_y with (x,y) = i-th pair of itertools.combinations(F,2), k = |F|+C(|F|,2) means 1.  (For nE=0 patterns with h>0 do not occur; their digit is 0.)
# The separation (beam search on the "first two free vertices" version, then exchange/add/remove letters) is heuristic; validity does not depend on it.
import numpy as np, itertools
from math import comb
from path import ff
class Path2:
    def __init__(s,M):
        s.M=M; s.blk={}; s.cmb={}; o={r:(np.asarray(M.ot[r][0]).astype(int),np.asarray(M.ot[r][1])) for r in (1,2,3,4)}
        for nE in (0,1):
            if nE: m2,m3,m4=o[2],o[3],o[4]; D=(M.v-5,5)
            else:                                        # B,A,A' become the edges 1,2,3 of a type whose edge 0 is empty
                def up(m): r=np.zeros_like(m); r[:,::2]=m[:,:8]; return r
                m2,m3,m4=[(up(o[r][0]),o[r][1]) for r in (1,2,3)]; D=(M.v,0)
            m=m3[0]; k=m[:,6]+m[:,7]==1; m=m[k]; u=m4[0]; h=(u[:,14]+u[:,15]==1)&(u[:,[6,7,10,11]].sum(1)==0)&(u[:,12:].sum(1)<5); u=u[h]      # N_x, then N_x(N_x-1)
            one=dict(q=np.r_[m[:,7],u[:,15]],a=np.r_[m[:,4:6],u[:,4:6]+u[:,8:10]+u[:,12:14]],n=np.r_[m[:,2:4],u[:,2:4]],i=np.r_[m3[1][k],m4[1][h]])
            nm=len(m); m=m4[0]; k=(m[:,6]+m[:,7]==1)&(m[:,10]+m[:,11]==1)&(m[:,14]+m[:,15]==0); m=m[k]
            G,inv=np.unique(np.concatenate([m[:,[7,11]],m[:,4:6]+m[:,12:14],m[:,8:10],m[:,2:4]],1),axis=0,return_inverse=True)      # q(s) q(t) a_0 a_1 a'_0 a'_1 n_0 n_1
            W1=np.ones((D[0]+1,D[1]+1,len(one["i"]))); W=[]; x=[np.arange(d+1) for d in D]
            for r in (0,1):
                a,n,d=one["a"][:,r],one["n"][:,r],(one["q"]==r).astype(int); t=ff(x[r][:,None],a)/ff(D[r],a+n+d); W1*=t[:,None] if r==0 else t[None]
                a,c,n,d=G[:,2+r],G[:,4+r],G[:,6+r],(G[:,0]==r).astype(int)+(G[:,1]==r); W.append(ff(x[r][:,None,None],a)*ff(np.maximum(x[r][None,:,None]-a,0),c)/ff(D[r],a+c+n+d))   # [free(s),free(t),group]
            cap=np.array([[max(1,min(comb(int(g+h),4),M.K+(1-M.v)//4)) for h in x[1]] for g in x[0]]); W1[:,:,nm:]/=-cap[:,:,None]
            s.blk[nE]=dict(D=np.array(D),one=one,W1=W1,G=G,inv=inv.ravel(),i4=m4[1][k],W=W,f=m2[0][:,2:4],i2=m2[1],cn=1/ff(np.array(D),m2[0][:,2:4]).prod(1),cl=[(q,u,e,np.nonzero((G[:,0]==q)&(G[:,1]==u)&(G[:,7]==e))[0]) for q in (0,1) for u in (0,1) for e in range(4)])
    def ends(s,B,b,z): q=ff(B["D"],B["f"]).prod(1); return ff(np.asarray(b)[...,None,:],B["f"]).prod(-1)/q,ff((B["D"]-z)[...,None,:],B["f"]).prod(-1)/q     # red, blue weights of the 2-types
    def tables(s,nE,T):
        """Q_x: U1[q,n_1,free_0,free_1]; N_x N_y: U2[q(s),q(t),n_1,free_0(s),free_0(t),free_1(s),free_1(t)]; 1: U0[f_1]: T-sums of the factors that depend on the type"""
        B=s.blk[nE]; a,c=B["D"]+1; o=B["one"]; U1=np.zeros((2,5,a,c)); U2=np.zeros((2,2,4,a,a,c,c)); t=np.bincount(B["inv"],T[B["i4"]],len(B["G"]))
        for q in (0,1):
            for n in range(5): j=(o["q"]==q)&(o["n"][:,1]==n); U1[q,n]=B["W1"][:,:,j]@T[o["i"][j]]
        for q,u,e,j in B["cl"]: U2[q,u,e]=((B["W"][0][:,:,j].reshape(a*a,-1)*t[j])@B["W"][1][:,:,j].reshape(c*c,-1).T).reshape(a,a,c,c)
        return U1,U2,np.bincount(B["f"][:,1],B["cn"]*T[B["i2"]],6)
    def options(s,nE,b,words):
        """for |F|=1..5 yields, for the options Q, NN, 1, the index into U1, U2, U0 and the coefficient [word,F,h,option]; b [m,2], words [m,n]"""
        D=s.blk[nE]["D"]; m,n=words.shape; q=words; one=np.stack([q==0,q==1],-1).astype(int); p=b[:,None]+np.cumsum(one,1)-one; z=b+one.sum(1); I=np.arange(m)[:,None,None]
        for f in range(1,min(5,n)+1):
            if (n,f) not in s.cmb: s.cmb[n,f]=np.array(list(itertools.combinations(range(n),f)))
            F=s.cmb[n,f]; o=one[I,F]; cs=np.cumsum(o,2); fr=p[I,F]-cs+o; Fr=cs[:,:,-1:]; qF=q[I,F]; h=np.arange(6-f); bl=np.stack([5-f-h,h],-1); cb=ff((D-z)[:,None],bl[None]).prod(-1)[:,None,:,None]   # [m,1,h,1]
            k=Fr-o; r=k[:,:,None]+bl[:,None]; c1=ff(r,k[:,:,None]).prod(-1)*cb*(r[...,1]<=D[1]); i1=(qF[:,:,None],np.minimum(r[...,1],4),fr[:,:,None,:,0],fr[:,:,None,:,1])
            i2=c2=None; r=Fr[:,:,None]+bl[:,None]; c0=ff(r,Fr[:,:,None]).prod(-1)*cb*(r[...,1]<=D[1]); i0=(np.minimum(r[...,1],5),)
            if f>1:
                x,y=np.triu_indices(f,1); k=Fr-o[:,:,x]-o[:,:,y]; r=k[:,:,None]+bl[:,None]; c2=ff(r,k[:,:,None]).prod(-1)*cb*(r[...,1]<=D[1])
                i2=(qF[:,:,None,x],qF[:,:,None,y],np.minimum(r[...,1],3),fr[:,:,None,x,0],fr[:,:,None,y,0],fr[:,:,None,x,1],fr[:,:,None,y,1])
            yield f,(i1,i2,i0),(c1,c2,c0)
    def value(s,nE,T,U,b,words,ch=False):
        """average count (summed over E if nE=1) of each (b[i],words[i]) with the best choice for every pattern; ch: also the choice string of the single word"""
        B=s.blk[nE]; z=b+np.stack([(words==0).sum(1),(words==1).sum(1)],1); red,blue=s.ends(B,b,z); v=(red+blue)@T[B["i2"]]; C=[]
        for f,ix,co in s.options(nE,b,words):
            t=np.concatenate([u[i]*c for u,i,c in zip(U,ix,co) if i],-1); v=v+t.min(-1).sum((1,2)); C+=["%x"%k for k in t[0].argmin(-1).ravel()] if ch else []
        return (v,"".join(C)) if ch else v
    def row(s,nE,b,word,ch):
        B=s.blk[nE]; M=s.M; D=B["D"]; b=np.array([b],int); w=np.array([word],int).reshape(1,-1); z=b+[[(w==0).sum(),(w==1).sum()]]; assert (b>=0).all() and (z<=D).all() and set(word)<={0,1}
        a,c=D+1; H=H1,H2,H0=np.zeros((2,5,a,c)),np.zeros((2,2,4,a,a,c,c)),np.zeros(6); r=np.zeros(M.N); red,blue=s.ends(B,b[0],z[0]); np.add.at(r,B["i2"],red+blue); r[M.one]-=1. if nE else 1./M.K; at=0
        for f,ix,co in s.options(nE,b,w):                # H1,H2,H0 = total coefficient of each entry of U1,U2,U0; the row is the transposed map of tables()
            m=co[0].shape[1:3]; n=m[0]*m[1]; k=np.array([int(x,16) for x in ch[at:at+n]]).reshape(m); at+=n; assert k.max()<=f+f*(f-1)//2; k0=0
            for i,c0,h0 in zip(ix,co,H):
                if i is None: continue
                j=k-k0; k0+=c0.shape[-1]; ok=(j>=0)&(j<c0.shape[-1]); P,h=np.nonzero(ok); np.add.at(h0,tuple(np.broadcast_to(u,c0.shape)[0,P,h,j[ok]] for u in i),c0[0,P,h,j[ok]])
        assert at==len(ch); np.add.at(r,B["i2"],H0[B["f"][:,1]]*B["cn"]); o=B["one"]; np.add.at(r,o["i"],(B["W1"]*H1[o["q"],o["n"][:,1]].transpose(1,2,0)).sum((0,1))); acc=np.zeros(len(B["G"]))
        for q,u,e,j in B["cl"]: acc[j]=((H2[q,u,e].reshape(a*a,c*c)@B["W"][1][:,:,j].reshape(c*c,-1))*B["W"][0][:,:,j].reshape(a*a,-1)).sum(0)
        np.add.at(r,B["i4"],acc[B["inv"]]); return r
    # ---- separation
    def starts(s,nE,T,U,width,top):
        """beam search for the cost "x,y = first two free vertices" (a sum over pairs of steps): [(b,word)], one for each of the `top` best end points z"""
        B=s.blk[nE]; D=B["D"]; I=np.eye(2,dtype=int); P=[(a,c) for a in range(D[0]+1) for c in range(D[1]+1)]; A=np.array([(a,c,q) for a,c in P for q in (0,1) if (a,c)[q]<D[q]]); ID={tuple(x):i for i,x in enumerate(A)}
        p,q=A[:,:2],A[:,2]; d=I[q]; PP=np.array(P); red=s.ends(B,PP,PP)[0]@T[B["i2"]]; blue=s.ends(B,PP,PP)[1]@T[B["i2"]]; red,blue=dict(zip(P,red)),dict(zip(P,blue))
        ok=((p[None]>=p[:,None]+d[:,None]).all(-1)); Q=np.zeros((len(A),)*2); fy=np.maximum(p[None]-d[:,None],0); S1=np.zeros((len(P),len(A)))
        for n in range(4):                               # n = |(B-x-y) & cell 1|
            r=np.array([3-n,n]); rest=ff(D-p-d,r).prod(-1)[None]
            opt=[U[1][q[:,None],q[None],n,p[:,None,0],fy[...,0],p[:,None,1],fy[...,1]]]
            for k,f0,f1 in ((q[:,None],p[:,None,0],p[:,None,1]),(q[None],fy[...,0],fy[...,1])):   # N_x, N_y; the other vertex of the pair is one of B-x (B-y) in its cell
                oth=q[None] if k is not q[None] and k.shape[0]>1 else q[:,None]; m=n+oth; opt.append(U[0][k,np.minimum(m,4),f0,f1]*(r+I[oth])[...,0]**(oth==0)*(r+I[oth])[...,1]**(oth==1)*(m<=4))
            Q+=np.min([np.broadcast_to(x,Q.shape) for x in opt],0)*rest
        Q*=ok
        for n in range(5): S1+=U[0][q,n,p[:,0],p[:,1]][None]*ff(D-PP[:,None],np.array([4-n,n])).prod(-1)
        res=[]
        for iz,z in enumerate(P):
            S=S1[iz]; best={}
            for a in range(z[0]+1):
                for c in range(z[1]+1):
                    g=a+c>=min(4,sum(z)); co=[np.array([red[a,c]])]*g; V=[np.zeros((1,len(A)))]*g; w=[((a,c),())]*g      # fewer than 4 red vertices block nothing
                    for u,pr in ((0,(a-1,c)),(1,(a,c-1))):
                        if pr in best: i=ID[pr+(u,)]; c0,V0,w0=best[pr]; co.append(c0+S[i]+V0[:,i]); V.append(V0+Q[i]); w+=[(x,y+(u,)) for x,y in w0]
                    if not co: continue
                    co=np.concatenate(co); k=np.argsort(co)[:width]; best[a,c]=(co[k],np.concatenate(V)[k],[w[i] for i in k])
            co,_,w=best[z]; k=int(co.argmin()); res.append((co[k]+blue[z],)+w[k])
        return [r[1:] for r in sorted(res,key=lambda r:r[0])[:top]]
    def improve(s,nE,T,U,b,w,steps=60):
        """steepest descent: exchange two letters, change, add or remove one letter, change b, or two of them that keep z"""
        D=s.blk[nE]["D"]; ev=lambda L: s.value(nE,T,U,np.array([x[0] for x in L]),np.array([x[1] for x in L],int).reshape(len(L),-1)); v=ev([(b,w)])[0]
        for _ in range(steps):
            n=len(w); N=set()
            for db in ((0,0),(1,0),(0,1),(-1,0),(0,-1)):
                c=(b[0]+db[0],b[1]+db[1]); N.add((c,w)); N|={(c,w[:i]+w[i+1:]) for i in range(n)}|{(c,w[:i]+(q,)+w[i:]) for i in range(n+1) for q in (0,1)}
            N|={(b,w[:i]+(1-w[i],)+w[i+1:]) for i in range(n)}|{(b,w[:i]+(w[j],)+w[i+1:j]+(w[i],)+w[j+1:]) for i in range(n) for j in range(i+1,n)}
            N={(c,x) for c,x in N if min(c)>=0 and sum(c)>=4 and len(x)<=13 and c[0]+x.count(0)<=D[0] and c[1]+x.count(1)<=D[1]}-{(b,w)}; new=(v,b,w)
            for l in {len(x) for _,x in N}: L=[y for y in N if len(y[1])==l]; t=ev(L); k=int(t.argmin()); new=min(new,(float(t[k]),)+L[k],key=lambda y:y[0])
            if new[0]>=v-1e-9*abs(v): break
            v,b,w=new
        return v,b,w
    def best(s,nE,T,width=60,top=6):
        """[(average count, summed over E, params)], increasing, different (b,word)"""
        U=s.tables(nE,T); st=s.starts(nE,T,U,width,top); R={s.improve(nE,T,U,b,w) for b,w in st}; out=[]
        for v,b,w in sorted(R): x,ch=s.value(nE,T,U,np.array([b]),np.array([w],int).reshape(1,-1),True); out.append((float(x[0]),(nE,tuple(map(int,b)),tuple(map(int,w)),ch)))
        return out
    def cuts(s,T,tol=1e-7):
        """[(row,("path2",nE),params)], row.T >= 0 for every non-2-colourable H, kept if row.T < -tol*max|row*M.col|, most violated first for each nE"""
        out=[]
        for nE in s.blk:
            seen=set()
            for val,p in s.best(nE,T):
                if val<(T[s.M.one] if nE else T[s.M.one]/s.M.K):
                    r=s.row(*p); key=tuple(np.round(r,9))
                    if key not in seen and r@T<-tol*np.abs(r*s.M.col).max(): seen.add(key); out.append((r,("path2",nE),p))
        return out
