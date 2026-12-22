# boxz.py v K state w scales.. -- c0..c4 : z in the box |N_j-K c_j|<=w for several scales of the box rows (scale 1 caps z at about 1.7e-8 w^2)
import sys,os,pickle,time,numpy as np; from l19 import Drv; from brsolve import boxrows; import sdp2
i=sys.argv.index("--"); v,K,w=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[4]); c=[float(z)*K for z in sys.argv[i+1:]]; q=pickle.load(open(sys.argv[3],"rb"))
for S in sys.argv[5:i]:
    os.environ["BXS"]=S; D=Drv(v,K,1); D.O=[]; D.act=q["act"]&D.spec; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]; D.box=np.zeros((0,D.M.N)); boxrows(D,[(z-w,z+w) for z in c]); P=sdp2.SDP(D.ns,D.blocks(D.x0)); t=time.time()
    Z=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=300,stop_neg=-1e-4); y=Z["dual"][0]; print(f"v={v} w={w} scale {S}: z {Z['z']:.3e} bound {Z['bound']:.3e} it {Z['it']} weight on the box rows {y[-len(D.box):].sum():.2f} [{time.time()-t:.0f}s]",flush=True)
