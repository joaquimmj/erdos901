import pickle,numpy as np,sys; from l4e import *
def pairstat(M):
    m,i=M.ot[4]; m=m.astype(int); a=m[:,3]+m[:,7]+m[:,11]+m[:,15]; b=m[:,12]+m[:,13]+m[:,14]+m[:,15]; m2,i2=M.ot[2]; return a,b,i,{int(q[3]):j for q,j in zip(m2,i2)}
if __name__=="__main__":
    for v in (21,22,23,24,25):
        M=LP4(v,41,1); T=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0)*M.col; a,b,i,two=pairstat(M); N=np.array([T[two[j]] for j in range(6)]); Q=np.bincount(a*6+b,T[i],36).reshape(6,6); V=Q-np.outer(N,N); s=np.sqrt(np.maximum(np.diag(V),0))
        print(v,"pairs/2 by intersection",np.round(N/2,1),"sd",np.round(s/2,2)); w,U=np.linalg.eigh(V[:5,:5]/4); print("   covariance eigenvalues",np.round(w,2),"top",np.round(U[:,-1],2),"second",np.round(U[:,-2],2))
