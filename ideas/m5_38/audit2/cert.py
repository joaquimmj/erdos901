# order rows of the real certificates (their tangent points, kinds, useV), as linear forms: rig.py versus my own evaluation of the SPEC from brute-force counts, versus simulated truth
import sys, io, contextlib, json, glob; h=sys.argv[1]
with contextlib.redirect_stdout(io.StringIO()): exec(open("cmp.py").read())
import rig, collections
def given(D,k,P):
    G=P["G"]; u=(np.arange(G)+1)/G; LX,LY=(np.array(P[q],float) for q in ("LX","LY")); uV=np.array(P["useV"],bool); N=(v-5)*K if k else v; pX=np.stack([u**(4-i) for i in range(5)]); pY=np.stack([(1-np.arange(G)/G)**(4-i) for i in range(5)]); XA,XB=tang(LX,pX); YA,YB=tang(LY,pY)
    V_=(N*XA*YA+(XB*D["dA"][:,None]).sum(0)*YA+(YB*D["dF"][:,None]).sum(0)*XA+np.einsum("ip,jp,ij->p",XB,YB,D["dd"]))/G; tot=np.zeros(G)
    for j in range(5 if k else 1):
        L1=np.array(P["L1"][j],float)
        if j==4: A,B=tang(L1,pX); tot+=(D["Cj"][4]*A+(B*D["S1"][4][:,None]).sum(0))/G; continue
        a,b,t1,t2,w=cells(G,j,"up"); L2=np.array(P["L2"][j],float); k1,k2=F(D,j,t1,t2,L1[a],L2[b]); k0=np.full(len(a),D["Cj"][j]*(5-j)*(4-j)*1.); kd=P["kind"][j]
        if len(kd)==G: kd=np.array([int(c) for s in kd for c in s])
        tot+=np.bincount(a,np.choose(kd,[k0,k1,k2])*w,G)
    return np.where(uV,V_,tot)
def truth(k):
    R=[l.split() for l in open(f"{here}/sim_{h}_{k}.txt")]; N=int(R[0][1]); return np.array([float(w[2])/N for w in R[1:] if w[0]=="X"])
O={}; print(h)
def test(P,name):
    k=P["k"]; G=P["G"]; D=tab(k)
    if (k,G) not in O: O[k,G]=rig.Ord(M,k,G)
    o=O[k,G]; Q=dict(P); Q["useV"]=np.array(P["useV"],bool)
    for q in ("LX","LY"): Q[q]=np.array(P[q],float)
    Q["L1"]=[np.array(l,float) for l in P["L1"]]; Q["L2"]=[np.array(l,float) for l in P["L2"]]; Q["kind"]=[np.array([int(c) for s in kd for c in s]) if len(kd)==G else np.asarray(kd) for kd in P["kind"]]
    r=o.row(Q)@T/norm(k)+1; m=given(D,k,Q)/norm(k); x=truth(k); c=m.reshape(10,G//10).sum(1); print(f"  {name} k={k} G={G}: rig {r:.9f}, mine {m.sum():.9f}, gap {abs(r-m.sum()):.1e}; simulated sum of P(some f starts in cell) {x.sum():.4f}; min over cells of bound-truth {(c-x).min():.2e}; V cells {int(Q['useV'].sum())}, kinds {dict(collections.Counter(int(q) for kd in Q['kind'] for q in kd))}",flush=True)
for f in sorted(glob.glob("certs/*.json"))[int(sys.argv[2]):int(sys.argv[3])]:
    for P in json.load(open(f))["order"]: test(P,f[6:-5])
for k in range(5) if sys.argv[4]=="1" else []: 
    o=O.setdefault((k,40),rig.Ord(M,k,40)); test(o.params(T),"params at T(H)")
