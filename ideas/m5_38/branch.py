# branch.py: case split on l(H) = sum_i c_i N_i, N_i = #{ordered pairs of edges with |e∩e'| = i} (i=0..5, N_5 = K).  Case a <= l <= b (integers):
#   (l-a)(b-l) >= 0,  l-a >= 0,  b-l >= 0,  (l-a) N_j >= 0,  (b-l) N_j >= 0.     As forms: N_i N_j = sum of T_4[m] over ordered m with |e0∩e1|=i, |e2∩e3|=j.
import numpy as np
class Br:
    def __init__(s,M):
        s.M=M; m4,i4=M.ot[4]; m4=np.asarray(m4); m2,i2=M.ot[2]; m2=np.asarray(m2); bit=lambda *S: sum(m4[:,q] for q in range(16) if all(q>>z&1 for z in S))
        s.C=np.zeros((6,6,M.N)); np.add.at(s.C,(bit(0,1),bit(2,3),i4),1.); s.N=np.zeros((6,M.N)); np.add.at(s.N,(m2[:,3],i2),1.); s.one=np.zeros(M.N); s.one[M.one]=1./M.K; s.N[5]=s.one*M.K
        assert abs(np.linalg.matrix_rank(s.N)-6)<=1
    def rows(s,c,a,b):
        c=np.array(c,float); l=c@s.N; ll=np.einsum("i,j,ijn->n",c,c,s.C); lN=np.einsum("i,ijn->jn",c,s.C); sc=max(1.,abs(a),abs(b)); out=[(("br","q"),(-ll+(a+b)*l-a*b*s.one)),(("br","lo"),l-a*s.one),(("br","hi"),b*s.one-l)]
        for j in range(5): out+= [(("br","lo",j),lN[j]-a*s.N[j]),(("br","hi",j),b*s.N[j]-lN[j])]
        return out
if __name__=="__main__":
    import sys,time,pickle; from l19 import Drv; import sdp2
    v,K=int(sys.argv[1]),int(sys.argv[2]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]; D.act[:]=True if len(sys.argv)>4 and sys.argv[4]=="all" else D.act; g=[i for i,a in enumerate(q["info"]) if a[0]!="ord"]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]; B=Br(D.M); P=sdp2.SDP(D.ns,D.blocks(D.x0)); n0=len(D.cuts)
    LS={"d2":([0,1,2,3,4,5],None),"cod":([0,0,1,3,6,10],None),"N1":([0,1,0,0,0,0],None),"N0":([1,0,0,0,0,0],None)}
    def run(name,a,b):
        del D.cuts[n0:]; del D.info[n0:]; c=LS[name][0] if name else None
        if c: 
            for t,r in B.rows(c,a,b): D.addrow(r,t)
        t=time.time(); R=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=5e-9,tmax=200,stop_neg=-1e-4); T=np.maximum(R["x"],0)*D.M.col; print(f"{name} [{a},{b}]: z {R['z']:.3e} bound {R['bound']:.3e} it {R['it']} N/K {(B.N@T/K).round(2)} [{time.time()-t:.0f}s]",flush=True)
    run(None,0,0)
    for z in sys.argv[5:]: n,a,b=z.split(","); run(n,int(a),int(b))
