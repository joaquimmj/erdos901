# brute force at v=20 (2^20 cuts) with 4 pairwise disjoint edges present, few rows per family
from brute import *
E=[tuple(range(5*i,5*i+5)) for i in range(4)]+[(0,5,10,15,1),(2,3,6,11,16)]
compare("disj20",E,20,0,5,int(sys.argv[1]))
