import sys, io, contextlib, json, glob; sys.argv=["cmp.py","rand"]
with contextlib.redirect_stdout(io.StringIO()): exec(open("cmp.py").read())
import rig
# row linearised at the projective plane of order 4 (v=21, every two edges meet in 1 point: Cj=0 for j!=1), evaluated on H_rand (v=21)
D5=[(i,(i+1)%21,(i+4)%21,(i+14)%21,(i+16)%21) for i in range(21)]; assert all(len(set(a)&set(b))==1 for a in D5 for b in D5 if a!=b)
M1=light(21,21); T1=ns["Tvec"](M1,D5)
for k in (1,2,3,4):
    C=ChainE(M1,k); _,r=C.row(T1); O=rig.Ord(M1,k,40); P=O.params(T1); R=[l.split() for l in open(f"{here}/sim_rand_{k}.txt")]; N=int(R[0][1]); u=1-int(R[0][3])/N
    print(f"k={k}: chaine.py row linearised at PG(2,4) gives on H_rand the 'bound' {(r@T)/K+1:.4f}; rig.py same linearisation point {(O.row(P)@T)/K+1:.4f}; P(greedy has a red edge) = {u:.4f}")
lo=1e9; neg=0; dec=0
for f in sorted(glob.glob("certs/*.json")):
    for P in json.load(open(f))["order"]:
        L=[float(x) for q in ("L1","L2") for l in P[q] for x in l]+[float(x) for q in ("LX","LY") for x in P[q]]; lo=min(lo,min(L)); neg+=float(P["y"])<0; assert all(len(s)==P["G"]-a for j in range(4) for a,s in enumerate(P["kind"][j])) and set("".join(s for j in range(4) for s in P["kind"][j]))<=set("012")
print("certificates: smallest tangent point L =",lo,"; negative y on order rows:",neg)
