# xb.py: extra square blocks of families the exact checker already knows (4.4 loc, 4.6 panel).  spec, e.g. "loc:10,9:4 locR:12,11:4 panel:3,9;4,9"
#   loc:sizes:Rmax  new cut sizes with |R|<=Rmax;   locR:sizes:Rmax  sizes already in the base, only 2<|R|<=Rmax;   panel:h,s;h,s
from loc import Loc; from panel import Panel
def add(D,spec):
    have={b[0] for b in D.P.blk+D.L.blk+D.N.blk+D.G1.blk+D.X}
    for t in spec.split():
        q=t.split(":")
        if q[0] in("loc","locR"): blk=[b for b in Loc(D.M,sizes=[int(a) for a in q[1].split(",")],Rmax=int(q[2])).blk]
        elif q[0]=="panel": blk=Panel(D.M,jobs=tuple(tuple(int(a) for a in p.split(",")) for p in q[1].split(";")),kernels=(0,)).blk
        else: raise ValueError(t)
        for b in blk:
            if b[0] not in have: have.add(b[0]); D.X.append(b)
