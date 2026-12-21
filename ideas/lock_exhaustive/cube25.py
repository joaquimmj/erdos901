"""v=25, x of degree 6 (perfect matching link), y in the block of x with 5+extra further edges: LB on the residual versus 37-|F|.  cube25.py extra seed mx"""
import sys,random,itertools
from test_game import run
ex,seed,mx=map(int,sys.argv[1:4]); R=random.Random(seed); n=23      # points 0..2 = rest of the block {x,y,.,.,.}, 3..22 = five 4-blocks of x
F=[(3,(0,1,2))]+[(1,tuple(range(3+4*i,7+4*i))) for i in range(5)]; p=list(range(3,23)); R.shuffle(p); F+=[(2,tuple(p[4*i:4*i+4])) for i in range(5)]+[(2,tuple(R.sample(range(23),4))) for _ in range(ex)]
print("edges fixed",len(F),"residual",37-len(F),run("%d 5 2 1e6 %d %d\n"%(n,mx,len(F))+"".join("%d %d\n"%(m,sum(1<<q for q in b)) for m,b in F))[0])
