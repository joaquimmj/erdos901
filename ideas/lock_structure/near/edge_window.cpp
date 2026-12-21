#include <bits/stdc++.h>
using namespace std; typedef unsigned U; mt19937_64 R(5);
int main(int n,char**A){int v=atoi(A[1]);vector<U>E;for(int i=2;i<n;i++)E.push_back(atoi(A[i]));U full=(1u<<v)-1;
 for(int x:{0,1,2,3}){double tot=0,mn=9;for(U f:E){double s=0;int N=3000;for(int t=0;t<N;t++){U W=f;while(__builtin_popcount(W)<5+x)W|=1u<<(R()%v);U c=R()&full&~W;int best=99;for(U d=W;;d=(d-1)&W){U z=c|d;int m=0;for(U e:E)m+=(e&z)==0||(e&~z)==0;best=min(best,m);if(!d)break;}s+=best;}s/=N;tot+=s;mn=min(mn,s);}printf("W=edge+%d: mean E min=%.3f best edge %.3f\n",x,tot/E.size(),mn);}}
