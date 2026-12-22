"""mk41.py pickle [out.json] [opts]: float dual -> certificate of SPEC41.md, then exact value of the file read back.  Run from the folder m38lp.
opts: ord=1 keeps the order rows; cov=0|1 forces the covering flag; eps=.. size (max|coefficient|*T bound) below which a term is dropped, default from the margin of the float dual; rmin=.. the same for the weight of a linear row.
Steps: names of the rows and blocks -> integer data; Z_b = D^-1 U Y U^T D^-1/sb = sum lam z z^T; cover polynomials to integers + repair by a multiple of w (posall enumerates all X); LP for mu; exact VALUE."""
import sys,os,json,pickle,time,hashlib,subprocess; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=['.',HERE,os.path.join(HERE,"..")]; import numpy as np, highspy; from math import factorial,ceil
from ev43 import *; from dom import domain; from jdom import J as JD; from cmp41 import orbits_mono,dec; from scipy.sparse import csc_matrix
NT=4; RB=30; t0=time.time(); say=lambda *a: print(*a,f"[{time.time()-t0:.0f}s]",flush=True)
DROP=("I","T","F","CC","DD")                                       # families without a specification: never needed
def posall(h,sym,q,N,K,s,b,J=None):
    """q: {sorted class monomial: integer}.  exact enumeration -> (min over covering X, worst p/(1+t^2/10)^2)"""
    nc=2<<h; txt=f"{h} {int(sym)} {len(q)}\n"+"".join(f"{len(m)} "+" ".join(map(str,list(m)+[nc]*(4-len(m))))+f" {c}\n" for m,c in sorted(q.items())); G,r=domain(h,s,b,K); G,r=(np.vstack([G]+[a for a,_ in J]),np.r_[r,[x for _,x in J]]) if J else (G,r); txt+=f"{len(G)}\n"+"".join(" ".join(map(str,g))+f" {x}\n" for g,x in zip(G,r)); d=os.path.join(HERE,"pos"); os.makedirs(d,exist_ok=True); f=os.path.join(d,hashlib.sha256(f"{N} {txt}".encode()).hexdigest()[:16])
    if not os.path.exists(f+".out"):
        open(f+".txt","w").write(txt); o=subprocess.run(["./posall4",f+".txt",str(N),str(NT)],capture_output=True,text=True,check=True,env=dict(os.environ,PRUNE="1")).stdout; assert "worst_ratio" in o,o; open(f+".out","w").write(o)
    o=open(f+".out").read(); mn=int(o.split(" min ")[1].split()[0]); r=float(o.split("worst_ratio ")[1].split()[0]); say(f"    enumeration h={h} N={N}: {o.split(chr(10))[0]}  worst p/w {r:.3g}"); return mn,r
def cover(v,K,h,s,N,p,J=None):
    """float p (indexed by the orbits of monomials) -> integer p + D*w >= 0, list [[rep, coef]], and the scale S (integer p ~ S * float p)"""
    sym=2*s+h==v; assert N==K-(-(-s*(v-h-s)//6)); G=cov_group(h,sym); rp=orbits_mono(h,sym); assert len(rp)==len(p); orb=[{tuple(sorted(g[k] for k in c)) for g in G} for c in rp]
    S=2.**60/sum(abs(float(x))*N**len(c) for x,c in zip(p,rp)); q=[round(Q(float(x))*Q(S)/len(o)) for x,o in zip(p,orb)]; W=[{0:100,2:20,4:1}.get(len(c),0)*factorial(len(c))//int(np.prod([factorial(c.count(u)) for u in set(c)] or [1])) for c in rp]; D=0
    for _ in range(4):
        mn,r=posall(h,sym,{m:x+D*w for x,w,o in zip(q,W,orb) for m in o},N,K,s,v-h-s,J)
        if mn>=0: return [[list(c),(x+D*w)*len(o)] for c,x,w,o in zip(rp,q,W,orb) if x+D*w],S,D*100/S
        D+=ceil(-r/100*(1+1e-9))+1
    raise AssertionError("repair failed")
def lp(S,c):
    """float LP: max c.x, EQ x=0, 0<=x<=1, x_ONE=1 (x=T/ub).  returns value, mu"""
    s=np.abs(c).max(); h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",NT); p=highspy.HighsLp(); C=csc_matrix(S.Ex); n=S.N; lo=np.zeros(n); lo[S.one]=1; p.num_col_=n; p.num_row_=len(S.Ex); p.col_cost_=-c/s; p.col_lower_=lo; p.col_upper_=np.ones(n); p.row_lower_=p.row_upper_=np.zeros(len(S.Ex)); p.a_matrix_.format_=highspy.MatrixFormat.kColwise; p.a_matrix_.start_,p.a_matrix_.index_,p.a_matrix_.value_=C.indptr,C.indices,C.data
    for q in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(q,1e-10)
    h.passModel(p); h.run(); return -h.getInfo().objective_function_value*s,np.array(h.getSolution().row_dual)*s
def convert(fn,ordr=0,covering=None,eps=None,rmin=None):
    P=pickle.load(open(fn,"rb")); v,K=P["v"],P["K"];  covering=v!=17 if covering is None else covering; import l11,l14; cb=os.path.basename(fn).startswith("cb"); D=(l11 if cb else l14).Drv(v,K,1,Rmax=P["Rmax"]); D.act=P["act"]; D.blocks(D.x0); n0=len(D.names); assert n0+len((P.get("pp") or {"V":[]})["V"])==len(P["names"]) and all(a[0]==b[0] and np.allclose(a[1],b[1]) for a,b in zip(D.names,P["names"]))
    raw=D.P.blk+D.L.blk+([] if cb else D.N.blk+D.G1.blk); M=D.M; S=Space(v,K); S.ubf=np.array(S.ub,float); S.sig=S.L[3]; S.Ex=np.array([S.eq(q) for q in S.sig],float)*S.ubf; S.Es=np.abs(S.Ex).max(1); S.Ex/=S.Es[:,None]; kd=(float(K))**S.d; y,Y=P["dual"]; nb=int(P["act"].sum()); rmin=abs(P["bound"])/2/len(y) if rmin is None else rmin; eps=abs(P["bound"])/2e6 if eps is None else eps; terms=[]      # (family, json object, float weight, float form in x, extra)
    S.branch=[int(z) for z in P["br"]] if P.get("br") else None; S.branch4=[int(z) for z in P["br4"]] if P.get("br4") else None
    say(f"v={v} {os.path.basename(fn)}: {len(y)} rows, {len(Y)} blocks")
    def add(fam,obj,w,form=None):
        if form is None: form=S.row(obj).astype(float)
        terms.append([fam,obj,w,form*S.ubf*w])
    lost=0.
    for (t,j,f),q in zip(P.get("brf",[]),y[len(y)-len(P.get("brf",[])):]):
        if q>=rmin: add("br",{"f":"br","t":t,"j":j},q/f)
    for (i,j,f),q in zip(P.get("spf",[]),y[len(y)-len(P.get("spf",[])):]):
        if q>0: add("sp",{"f":"sp","p":i,"q":j},q/f)
    for tag,q in zip(D.tag[P["act"]],y[:nb]):
        kind=tag.split(":")[0]
        if q<rmin: lost+=q; continue
        if kind not in("P","C","D"): lost+=q; continue
        if kind!="P" and not covering: lost+=q; continue
        a,c=[list(map(int,z.split(","))) for z in tag.split(":")[1].split("|")]; o={"f":kind,"a":a,**({"c":c} if kind=="P" else {"r":c})}; f=S.row(o).astype(float); add(kind,o,q/np.abs(f*kd).max(),f)
    for a,q in zip(P["info"],y[nb+M.N:]):
        f=a[-1]
        if q<rmin: lost+=q; continue
        if a[0]=="path": i,b,w=a[2]; add("path",{"f":"path","i":int(i),"b":[int(z) for z in b],"w":[int(z) for z in w]},q/f)
        elif a[0]=="dist": add("dist",{"f":"dist","m":[int(z) for z in M.ot[4][0][a[1][1]]]},q/f)
        elif a[0] in("cov","cov3") and covering:
            if q<1e-9: lost+=q; continue
            h,s,N=(int(z) for z in a[1]); Wt=P.get("jw",{}).get(s,[]) if h==3 else []; jd=JD(h,s,v-h-s,K) if Wt else None; p,sc,d=cover(v,K,h,s,N,a[2],[jd.row(z) for z in Wt]); rep=sorted({min(jd.orbit(z)) for z in Wt}); say(f"  cov h={h} s={s} weight {q:.2e}: repair p + d*w with d={d:.2e}"); add(f"cov{h}",{"f":"cov","h":h,"s":s,"p":p,**({"w":[[int(z) for z in x] for x in rep]} if Wt else {})},q/f/sc)
        elif a[0]=="sep" and ":3|2|" in a[1]:
            c=[tuple(map(int,z.split(","))) for z in a[1].split(" ")[0].split("|")[2:]]; o={"f":"P","a":[sum(z) for z in c],"c":[z[1] for z in c]}; g=S.row(o).astype(float); add("P",o,q/np.abs(g*kd).max(),g)
        elif a[0]=="ord" and ordr and a[1]["k"]>=1 and q>1e-9:
            o=a[1]; G=o["G"]; assert not np.any(o["useV"]); e=[]
            for j in range(4): z=np.asarray(o["kind"][j]); e.append(["".join(map(str,z[D.O[0].a==g])) for g in range(G)])
            dc=lambda x: "%.12f"%max(float(x),0.); r={"f":"ord","k":int(o["k"]),"G":G,"L1":[[dc(x) for x in l] for l in o["L1"]],"L2":[[dc(x) for x in l] for l in o["L2"]][:4],"kind":e}
            add("ord",r,q/f)
        else: lost+=q
    say("  rows done:",len(terms),"kept, total weight of the rows left out (families without specification, order rows, [COV] when not allowed)",f"{lost:.1e}")
    sq=[]
    for (nm,d),U,q,b in zip(P["names"],P["U"],Y,raw):
        n=len(d); U=np.eye(n) if U.shape[1]==n else U; L,V=np.linalg.eigh((q+q.T)/2)
        if nm[0]=="A": o={"f":"A","d":[int(z) for z in nm[1]],"R":[int(z) for z in nm[2]]}
        elif nm[0]=="B": o={"f":"B%d"%nm[1]}
        elif nm[0]=="G1": o={"f":"G1","d":[int(z) for z in nm[1]],"n":[int(z) for z in nm[2]]}
        elif nm[0]=="panel": o={"f":"panel","h":int(nm[1]),"s":int(nm[2])}; assert nm[3]==0
        else:
            o={"f":"loc","s":int(nm[0]),"e":int(nm[1]),"R":[z for z in range(4) if nm[4]>>z&1],"mode":int(nm[3])}
            if o["mode"]==1 and not covering: continue
        if L[-1]<eps: continue
        if nm[0]=="panel" and L.sum()<abs(P["bound"])/20: continue                # expensive blocks without a real weight
        fam=o["f"] if o["f"]!="loc" else "loc%d"%o["mode"]; ks=[dec(k)[::-1] if fam[:3]=="loc" else tuple(S.unkey(o,k)) if fam not in("B0",) else int(k) for k in b[1]]; B=S.block(o); ix={int(k):j for j,k in enumerate(B[0])}
        E={k:(j,1) for j,k in enumerate(ks)}
        if nm[0]=="panel" and nm[4]:
            for j,(a,x) in enumerate(ks):
                h=o["h"]; pr=(5-a-bin(x).count("1"),int(format(x,f"0{h}b")[::-1],2))
                if pr!=(a,x): E[pr]=(j,nm[4])
                elif nm[4]<0: del E[a,x]
        Zv=U@V; Zv=Zv/d[:,None]; keep=[]
        for l in np.argsort(-L):
            if L[l]<eps: break
            z=np.zeros(len(B[0])); vec={}
            for k,(j,sg) in E.items():
                i=ix.get(S.key(o,k)); 
                if i is not None: z[i]=vec[k]=sg*Zv[j,l]
            big=np.abs(z).max(); z=np.rint(z/big*2**26); vi=[[list(k) if isinstance(k,tuple) else k,int(z[ix[S.key(o,k)]])] for k in vec if z[ix[S.key(o,k)]]]; w=L[l]/P["sb"]*(big/2**26)**2
            form=np.bincount(B[3],B[4].astype(float)*z[B[1]]*z[B[2]],S.N)/B[5]*S.ubf*w
            if np.abs(form).sum()<eps*10: continue
            terms.append([fam,(json.dumps(o),vi),w,form])
    for (nm,d),U,q,V in zip(P["names"][n0:],P["U"][n0:],Y[n0:],P["pp"]["V"] if P.get("pp") else []):      # one copy of an isotypic part of the pair-pair matrix: columns of V are vectors on the keys
        o={"f":"pp","k":int(nm[1])}; B=S.block(o); n=len(d); U=np.eye(n) if U.shape[1]==n else U; L,W=np.linalg.eigh((q+q.T)/2); assert np.array_equal(B[0],P["pp"]["keys"]); fo=np.array([1 if S.swp(int(x),nm[1])==x else 2 for x in B[0]])
        for l in np.argsort(-L):
            if L[l]<eps: break
            z=(V@((U@W[:,l])/d))*fo; big=np.abs(z).max(); z=np.rint(z/big*2**RB); w=L[l]/P["sb"]*(big/2**RB)**2; form=np.bincount(B[3],B[4].astype(float)*z[B[1]]*z[B[2]],S.N)*S.ubf*w
            if np.abs(form).sum()<eps*10: continue
            terms.append(["pp",(json.dumps(o),[[S.unkey(o,k),int(x)] for k,x in zip(B[0],z) if x]),w,form])
    say("  terms",len(terms),dict((f,sum(t[0]==f for t in terms)) for f in dict.fromkeys(t[0] for t in terms)))
    F=np.array([t[3] for t in terms]); fam=np.array([t[0] for t in terms]); val,_=lp(S,F.sum(0)); say(f"  float VALUE of the dual as converted {val:.3e}")
    for f in dict.fromkeys(fam):
        if len(set(fam))>1: print(f"      without {f}: {lp(S,F[fam!=f].sum(0))[0]:.2e}",end="")
    print()
    return S,terms,covering
def export(S,terms,covering,out,bits=170):      # the pp vectors have 30 bits, so their weights are about 2^-97: 100 bits would round them to 0
    """integers: every weight times 2^bits; the equality multipliers are recomputed for the rounded weights"""
    rows=[]; bl={}
    for fam,o,w,_ in terms:
        w=round(Q(float(w))*2**bits)
        if not w: continue
        if isinstance(o,tuple): bl.setdefault(o[0],[]).append([w,o[1]])
        else: rows.append({**o,"y":w})
    C=dict(format=f"m5-{S.K}/1",v=S.v,K=S.K,covering=covering,**({"branch":S.branch} if S.branch else {}),**({"branch4":S.branch4} if S.branch4 else {}),eq=[],rows=rows,blocks=[{**json.loads(k),"Y":Y} for k,Y in bl.items()]); v0,c,part=evaluate(C,S,detail=True); two=2**bits; mu=[0]*len(S.sig)
    for it in range(3):                                              # refine mu: the LP is solved again on the exact residual
        cur=np.array([float(x/two) for x in c],float)*S.ubf; _,m=lp(S,cur); best=None
        for sg in(1,-1):
            q=[round(Q(float(sg*x/e))*two) for x,e in zip(m,S.Es)]; c2=c+sum((S.eq(z).astype(object)*x for z,x in zip(S.sig,q) if x),np.zeros(S.N,object)); val=S.K*c2[S.one]+sum(x*u for i,(x,u) in enumerate(zip(c2,S.ub)) if i!=S.one and x>0)
            if best is None or val<best[0]: best=(val,c2,q)
        if it and best[0]>=last: break
        last,c,mu=best[0],best[1],[a+b for a,b in zip(mu,best[2])]; say(f"  exact VALUE/2^{bits} with rounded mu: {float(Q(last)/two):.6e}")
    C["eq"]=[[list(z),x] for z,x in zip(S.sig,mu) if x]; os.makedirs(os.path.dirname(out),exist_ok=True); json.dump(C,open(out,"w"),separators=(",",":")); val,_,_=evaluate(json.load(open(out)),S); assert val==last
    fams={}
    for f,x in part.items(): fams[f]=float(sum(abs(float(q))*u for q,u in zip(x,S.ub))/two)
    print("  exact size sum|c|*Tmax by family:",{f:float(f"{x:.2e}") for f,x in fams.items()}); say(f"RESULT v={S.v} covering={covering} VALUE*2^-{bits} = {float(Q(val)/two):.6e} {'NEGATIVE' if val<0 else 'NOT NEGATIVE'}; exact VALUE = {val}; {len(rows)} rows, {sum(len(b) for b in bl.values())} squares in {len(bl)} blocks, {len(C['eq'])} equalities, {os.path.getsize(out)//1024} kB -> {os.path.basename(out)}"); return val
if __name__=="__main__":
    a=[x for x in sys.argv[1:] if "=" not in x]; o=dict(x.split("=") for x in sys.argv[1:] if "=" in x); S,terms,cv=convert(a[0],int(o.get("ord",0)),None if "cov" not in o else bool(int(o["cov"])),float(o["eps"]) if "eps" in o else None,float(o["rmin"]) if "rmin" in o else None)
    export(S,terms,cv,a[1] if len(a)>1 else os.path.join(HERE,"..","certs",f"c_{S.v}_{S.K}.json"))
