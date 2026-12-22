import sys,random,io,contextlib; sys.dont_write_bytecode=True
from fractions import Fraction as F
import check42 as C
rng=random.Random(1); top=17640; n=0
assert 10*C.EDGES**2==top
for _ in range(3000):
    cuts=sorted(rng.sample(range(top+1),rng.randint(0,5))); iv=[(a,b-1) for a,b in zip([0]+cuts,cuts+[top+1]) if a<=b-1]
    iv=[(max(0,a-rng.choice([0,0,1,50])),b+rng.choice([0,0,0,0,1,50,-1])) for a,b in iv]; iv=[(a,b) for a,b in iv if a<=b]; rng.shuffle(iv)
    if iv and rng.random()<.2: iv.pop()
    s=bytearray(top+1)
    for a,b in iv:
        for i in range(a,min(b,top)+1): s[i]=1
    w=s.find(0); assert C.gap(iv)==(None if w<0 else w),(iv,w,C.gap(iv)); n+=1
print('gap ok',n)
# end-to-end verdict with check() stubbed
def run(files):
    C.check=lambda p: files[int(p)]
    b=io.StringIO()
    with contextlib.redirect_stdout(b): rc=C.main([str(i) for i in range(len(files))])
    return rc,b.getvalue().strip().split('\n')[-1][:110]
full=[(v,v>17,None,F(-1)) for v in range(17,30)]
print(run(full)); print(run(full[:-1])); wo=[f for f in full if f[0]!=23]
print(run(wo+[(23,True,(0,950),F(-1)),(23,True,(951,17640),F(-1))])); print(run(wo+[(23,True,(0,950),F(-1)),(23,True,(952,17640),F(-1))]))
print(run(wo+[(23,True,(0,950),F(-1)),(23,True,(951,17640),F(0))])); print(run(wo+[(23,True,(0,950),F(-1)),(22,True,(951,17640),F(-1))])); print(run(wo+[(23,False,(0,950),F(-1)),(23,True,(951,17640),F(-1))]))
print(run(full+[(23,True,None,F(1))])); print(run(full+[(16,False,None,F(-1))])); print(run(wo+[(16,False,None,F(-1))]))
