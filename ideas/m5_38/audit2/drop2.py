import sys, io, contextlib, glob, pickle; sys.argv=["cmp.py","toft"]
with contextlib.redirect_stdout(io.StringIO()): exec(open("cmp.py").read())
import rig
E0=[(0,1,2,3,4),(5,6,7,8,9),(10,11,12,13,14)]; M0=light(17,51); T0=ns["Tvec"](NS(**{**M0.__dict__}),E0)   # 3 disjoint edges: only |e&f|=0
for k in (1,2,3,4):
    C=ChainE(M0,k); _,r=C.row(T0); O=rig.Ord(M0,k,40); print(f"k={k}: row linearised at 3 disjoint edges, on the 51-edge non-2-colourable H (truth: must be >= 1): chaine.py {(r@T)/K+1:.4f}, rig.py {(O.row(O.params(T0))@T)/K+1:.4f}")
Cs={k:ChainE(light(21,37),k,4) for k in (1,2,3,4)}; n=0; hit=[]
for f in sorted(glob.glob("g4/pe_*_*.pkl")):
    v_=int(f.split("_")[1]); Ts=[t[1] for t in pickle.load(open(f,"rb"))["tags"] if isinstance(t,tuple) and t[0]=="chain"]
    for T_ in Ts:
        if len(T_)!=1062: continue
        for k,C in Cs.items():
            c=C.Cj@T_; n+=1
            for j in range(5):
                if k<=5-j and c[j]<1e-9: hit.append((f,k,j))
print("stored LP points x k tested:",n,"; j-blocks dropped by the 1e-9 test:",len(hit),hit[:5])
