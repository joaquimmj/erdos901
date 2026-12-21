import pickle, sys, numpy as np
from l4c import *; import orders
def m3full(M):
    m3=M3(M); m,_=M.ot[3]; m3.ot=[(int(q[7]),int(q[3]),int(q[5]),int(q[6])) for q in m]; return m3
if __name__=="__main__":
    v=int(sys.argv[1]); P=pickle.load(open(f"g4/pool_{v}_37.pkl","rb")); M=LP4(v,37); m3=m3full(M); V=orders.tables(m3)
    for T in [t for t in P["tags"] if isinstance(t,tuple)][-2:]: val,row,p,ch=orders.worst(m3,V,T[1],37); print(f"v={v} worst placement of one edge: E[#critical]={val:.4f} P={p} {ch}")
