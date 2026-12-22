"""final41.py [v ...]: for each file certs/c_v_41.json, read back: exact VALUE (ev41) and exact enumeration (posall) of every cover polynomial as it stands in the file.  Run from m38lp."""
import sys; from mk41 import *
for v in map(int,sys.argv[1:] or range(17,30)):
    C=json.load(open(os.path.join(HERE,"..","certs",f"c_{v}_41.json"))); assert C["v"]==v; S=Space(v); ok=True; cv=[]; ords=sum(r["f"]=="ord" for r in C["rows"])
    for r in C["rows"]:
        if r["f"]=="cov" and num(r["y"])>0:
            h,s=r["h"],r["s"]; b=v-h-s; sym=s==b; G=cov_group(h,sym); q=defaultdict(int)
            for k,x in r["p"]:
                O={tuple(sorted(g[c] for c in k)) for g in G}; assert type(x) is int and x%len(O)==0
                for m in O: q[m]+=x//len(O)
            full={m:0 for c in orbits_mono(h,sym) for m in {tuple(sorted(g[k] for k in c)) for g in G}}; full.update(q); mn,_=posall(h,sym,full,41-(-(-s*b//6))); ok&=mn>=0; cv.append((h,s,mn))
    val,_,_=evaluate(C,S); print(f"FINAL v={v} covering={C['covering']} VALUE*2^-100 {float(val/2**100):.6e} {'ACCEPT' if val<0 and ok else 'REJECT'} cov (h,s,min p over covering X) {cv} order rows {ords}",flush=True)
