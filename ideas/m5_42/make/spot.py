"""spot.py cert.json n : exact c[o] of a real certificate on n random orbits, recomputed only with ref41.py (Fractions), against ev41.evaluate"""
import sys; from ev41 import *
C=json.load(open(sys.argv[1])); S=Space(C["v"]); v=S.v; val,c,_=evaluate(C,S); rng=np.random.default_rng(7); os_=rng.choice(S.N,int(sys.argv[2]),replace=False).tolist(); by=defaultdict(list); [by[S.canon[lift(m)]].append(m) for r in(1,2,3,4) for m in S.L[r]]
fz=lambda k: tuple(map(fz,k)) if isinstance(k,list) else k
fb={"A":lambda m,b:blk_A(m,b["d"],b["R"]),"B0":lambda m,b:blk_B0(m),"B1":lambda m,b:blk_B1(m),"G1":lambda m,b:blk_G1(m,b["d"],b["n"]),"loc":lambda m,b:blk_loc(m,v,b["s"],b["e"],b["R"],b["mode"],1 if b["mode"]==0 or b["s"]==2 else S.dmin),"panel":lambda m,b:blk_panel(m,v,b["h"],b["s"])}
fr={"P":lambda m,r:row_P(m,tuple(r["a"]),tuple(r["c"])),"C":lambda m,r:row_C(m,tuple(r["a"]),*r["r"]),"D":lambda m,r:row_D(m,tuple(r["a"]),r["r"][0],S.dmin),"dist":lambda m,r:row_dist(m,tuple(r["m"])),"path":lambda m,r:row_path(m,v,r["i"],tuple(r["b"]),r["w"]),"cov":lambda m,r:sum(num(x)*cov_mono(m,r["h"],r["s"],tuple(k)) for k,x in r["p"])}
Y=[[(num(w),{fz(k):x for k,x in z}) for w,z in b["Y"]] for b in C["blocks"]]; mu={tuple(k):num(x) for k,x in C["eq"]}
ORD=[S.row(q)*num(q["y"]) for q in C["rows"] if q["f"]=="ord"]      # the order rows are not recomputed independently here
for o in os_:
    if o==S.one: continue
    t=sum((x[o] for x in ORD),Q(0))
    for m in by[o]:
        r=nedges(m); t+=sum(num(q["y"])*fr[q["f"]](m,q) for q in C["rows"] if q["f"]!="ord")
        for b,Z in zip(C["blocks"],Y):
            for (p,q),x in fb[b["f"]](m,b).items():
                if x: t+=x*sum(w*z[p]*z[q] for w,z in Z if p in z and q in z)
        if r==4: t+=mu.get(merge(m,(0,1,2)),0)
        if r==3: t-=S.K*mu.get(m,0)
    assert t==c[o],(o,t,c[o])
print(sys.argv[1],"spot check exact on orbits",os_,"value",float(val))
