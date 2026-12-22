"""refcheck41.py cert.json : slow reference evaluation of a certificate of SPEC41.md (for small v, or for testing a real checker on a few families).  Not the production checker: cover polynomials
are only checked by plain enumeration (h<=2), no order rows with outward rounding (50-digit decimals: refuses them)."""
import sys,json; from ref41 import *
num=lambda x: Q(x) if isinstance(x,(int,str)) else (_ for _ in ()).throw(ValueError("inexact number"))
def space(v):
    L={0:[(v,)]}
    for r in range(4): L[r+1]=[x for m in L[r] for x in extend(m)]
    return L
def check(C):
    v,K=C["v"],C["K"]; cov=C["covering"]; dmin=-(-(v-1)//4); L=space(v); orb={m:canon(m) for m in L[4]}; types=[m for r in (1,2,3,4) for m in L[r]]; one=canon(lift((v-5,5))); c={o:Q(0) for o in orb.values()}
    def add(f,y,const=0):
        assert y>=0; c[one]+=y*const/K
        if y:
            for m in types: c[orb[lift(m)]]+=y*f(m)
    for s,mu in C["eq"]:
        s=tuple(s); assert s in set(L[3])
        for m in extend(s): c[orb[m]]+=num(mu)
        c[orb[lift(s)]]-=K*num(mu)
    for r in C["rows"]:
        y=num(r["y"]); f=r["f"]; t=lambda k: tuple(r[k]); assert cov or f not in("C","D","cov"),"covering hypothesis"
        if f in "PCD": assert t("a") in L[3]
        if f=="P": assert all(0<=x<=z for x,z in zip(r["c"],r["a"])) and len(r["c"])==8; add(lambda m: row_P(m,t("a"),t("c")),y)
        elif f=="D": assert r["a"][r["r"][0]]>0; add(lambda m: row_D(m,t("a"),r["r"][0],dmin),y)
        elif f=="C": i,j=r["r"]; assert r["a"][i]*(r["a"][j]-(i==j))>0; add(lambda m: row_C(m,t("a"),i,j),y)
        elif f=="dist": assert t("m") in orb; add(lambda m: row_dist(m,t("m")),y)
        elif f=="path":
            D=(v-10+r["i"],5-r["i"],5-r["i"],r["i"]); assert all(0<=b and b+r["w"].count(q)<=d for q,(b,d) in enumerate(zip(r["b"],D))); add(lambda m: row_path(m,v,r["i"],t("b"),r["w"]),y)
        elif f=="cov":
            h,s=r["h"],r["s"]; b=v-h-s; N=K-(-(-s*b//6)); assert 1<=h<=2 and s>=1 and b>=1; p=[(tuple(k),num(x)) for k,x in r["p"]]; H=1<<h; sym=s==b
            def comps(n,k): yield from ((x,)+z for x in range(n+1) for z in comps(n-x,k-1)) if k else ((),)
            for X in comps(N,2*H):
                if all(any(X[U] for U in range(H) if U&~A==0) or any(X[H+U] for U in range(H) if U&A==0) for A in range(H)): assert cov_poly(p,h,sym,X)>=0,X
            add(lambda m: sum(x*cov_mono(m,h,s,k) for k,x in p),y,sum(x for k,x in p if not k))
        else: raise ValueError(f)
    for B in C["blocks"]:
        f=B["f"]; g={"A":lambda m:blk_A(m,B["d"],B["R"]),"B0":blk_B0,"B1":blk_B1,"G1":lambda m:blk_G1(m,B["d"],B["n"]),"loc":lambda m:blk_loc(m,v,B["s"],B["e"],B["R"],B["mode"],1 if B["mode"]==0 or B["s"]==2 else dmin),"panel":lambda m:blk_panel(m,v,B["h"],B["s"])}[f]
        assert f!="loc" or B["mode"]==0 or (cov and B["s"] in(1,2)); fz=lambda k: tuple(map(fz,k)) if isinstance(k,list) else k; Z=[(num(w),{fz(k):num(x) for k,x in z}) for w,z in B["Y"]]; assert all(w>=0 for w,_ in Z)
        add(lambda m: sum((x*sum(w*z.get(p,0)*z.get(q,0) for w,z in Z) for (p,q),x in g(m).items()),Q(0)),Q(1))
    return c[one]*K+sum(max(x,0)*Tb(o,K) for o,x in c.items() if o!=one)
def toy(v,K):
    """first moment: E f(S) = 2 C(s,5)/C(v,5) K < 1 for v = 2s, written with the loc blocks (R empty, z = 1); expected value K (K rho - 1)"""
    s=v//2; rho=Q(2*comb(s,5),comb(v,5)); L=space(v); key=[[x0,x1,x2,5-x0-x1-x2] for x0 in range(6) for x1 in range(6-x0) for x2 in range(6-x0-x1)]; eq={}
    blocks=[dict(f="loc",s=s,e=e,R=[],mode=0,Y=[[str(Q(comb(5,e)*comb(v-5,s-e),comb(v,s))),[[k,1] for k in key]]]) for e in range(6) if 0<=s-e<=v-5]
    # L(T) = rho*Sum4 - Sum3 ; EQ[sigma] summed: Sum4 = K Sum3 ; then Sum3 = K Sum2 (sigma with e3=e2), Sum2 = K Sum1 (sigma with e1=e2=e3)
    for m in L[3]: eq[m]=eq.get(m,0)-rho
    rep=lambda m: (m[:len(m)//2]+(0,)*len(m)+m[len(m)//2:])
    for m in L[2]: q=rep(m); eq[q]=eq.get(q,0)-(K*rho-1)
    q=rep(rep((v-5,5))); eq[q]=eq.get(q,0)-K*(K*rho-1)
    return dict(format="m5-41/1",v=v,K=K,covering=False,eq=[[list(m),str(x)] for m,x in eq.items()],rows=[],blocks=blocks),K**2*K*(K*rho-1)
if __name__=="__main__":
    if len(sys.argv)>1: val=check(json.load(open(sys.argv[1]))); print("value",val,float(val),"ACCEPT" if val<0 else "REJECT")
    else:
        C,e=toy(10,41); json.dump(C,open("toy_10_41.json","w")); val=check(C); print("toy v=10 K=41: value",val,"expected",e,"or the same divided by K^2",e/41**2)
