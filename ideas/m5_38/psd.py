# psd.py: sum-of-squares rows on 4-types. Fixed ordered pair (e1,e2) of type s; t = type of e3 relative to (e1,e2).
#  sym:  sum over (e1,e2) of (sum_t a_t N_t)^2 >= 0                      (N_t = number of e3 of type t; the constant is a combination of the N_t)
#  reg r: sum over (e1,e2) of sum_{x in region r} (L(x)-mean_r L)^2 >= 0,  L(x)=sum_t a_t n_t(x), n_t(x) = number of e3 of type t containing x
import numpy as np
class Psd:
    def __init__(s,M):
        s.M=M; m4,i4=M.ot[4]; s.B={}   # block -> (types list, list of (t,t',coef,i))
        for m,i in zip(m4,i4):
            sg=(int(m[1]+m[5]+m[9]+m[13]),int(m[2]+m[6]+m[10]+m[14]),int(m[3]+m[7]+m[11]+m[15])); reg=(M.v-sum(sg),)+sg
            t=tuple(int(m[4+r]+m[12+r]) for r in range(4)); u=tuple(int(m[8+r]+m[12+r]) for r in range(4))
            s.B.setdefault((sg,"sym"),{}).setdefault((t,u),[]).append((1.,i))
            for r in range(4):
                if reg[r]>1 and t[r] and u[r]:
                    c=int(m[12+r])-t[r]*u[r]/reg[r]
                    if t[r]<reg[r] and u[r]<reg[r] and c: s.B.setdefault((sg,r),{}).setdefault((t,u),[]).append((c,i))
        s.ix={b:{t:k for k,t in enumerate(sorted({q[0] for q in d}|{q[1] for q in d}))} for b,d in s.B.items()}
    def mats(s,T):
        for b,d in s.B.items():
            ix=s.ix[b]; X=np.zeros((len(ix),)*2)
            for (t,u),l in d.items(): X[ix[t],ix[u]]=sum(c*T[i] for c,i in l)
            yield b,ix,(X+X.T)/2
    def cuts(s,T,tol=1e-7,per=6):
        out=[]; wst=[]
        for b,ix,X in s.mats(T):
            D=np.sqrt(np.maximum(np.diag(X),1e-3)); w,U=np.linalg.eigh(X/D/D[:,None]); wst.append((w[0],b))
            for q in range(min(per,len(w))):
                if w[q]<-tol:
                    a=U[:,q]/D; r=np.zeros(s.M.N)
                    for (t,u),l in s.B[b].items():
                        z=a[ix[t]]*a[ix[u]]
                        for c,i in l: r[i]+=c*z
                    out.append((r,b,a))
        return out,sorted(wst,key=lambda q:q[0])[:4]
if __name__=="__main__":
    import sys,pickle; from l4e import *; import gold
    E,v=gold.toft(); M=LP4(v,51); T=gold.Tvec(M,[tuple(sorted(e)) for e in E]); P=Psd(M); _,w=P.cuts(T); print("51-edge example: smallest normalised eigenvalues (must be >= -1e-12)",[(f"{a:.1e}",b) for a,b in w])
    for v in (21,22,23,24):
        M=LP4(v,38); P=Psd(M); T=[t for t in pickle.load(open(f"g4/pe_{v}_38.pkl","rb"))["tags"] if t[0]=="chain"][-1][1]; c,w=P.cuts(T); print(f"v={v} K=38 LP optimum: {len(c)} violated squares, worst",[(round(a,4),b) for a,b in w],flush=True)
