import sys; sys.path.insert(0,"../refute41")
from r_blocks import *
bad=0; w=0.; c=0
for n in (1,2,3):
    for d in range(2*n,10 if n<3 else 9):
        for x in range(min(d,5)+1):
            for y in range(min(d,5)+1):
                for t in range(max(0,x+y-d),min(x,y)+1):
                    a,b=float(kb(n,d,x,y,t)),float(kern(n,d,x,y,t)); c+=1; bad+=not(abs(a-b)<1e-12); w=max(w,abs(a-b))
                    if (n,d,x,y,t) in ((2,6,3,3,1),(3,8,4,4,2),(2,7,4,3,2)): print(n,d,x,y,t,a,b)
print(c,"cases, not equal:",bad,w)
