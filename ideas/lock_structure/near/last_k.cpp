#include <bits/stdc++.h>
using namespace std; typedef unsigned U; mt19937_64 R(5);
int main(int n,char**A){int v=atoi(A[1]);vector<U>E;for(int i=2;i<n;i++)E.push_back(atoi(A[i]));
 vector<int>p(v);iota(p.begin(),p.end(),0);U full=(1u<<v)-1;
 for(int k:{2,3,4,5,6,7,8,9,10}){double sm=0,sg=0,sz=0;int N=k<8?20000:5000;for(int t=0;t<N;t++){shuffle(p.begin(),p.end(),R);U W=0;for(int i=0;i<k;i++)W|=1u<<p[i];U c=R()&full;
  int best=99;for(int s=0;s<1<<k;s++){U d=c&~W;for(int i=0;i<k;i++)if(s>>i&1)d|=1u<<p[i];int m=0;for(U e:E)m+=(e&d)==0||(e&~d)==0;best=min(best,m);}sm+=best;
  U r=c&~W,b=full&~W&~c,left=W;for(int i=0;i<k;i++){int bx=-1;double bd=-1,bs=0;for(int q=0;q<k;q++){int x=p[q];if(!(left>>x&1))continue;double D=0;for(U e:E)if(e>>x&1){int j=__builtin_popcount(e&left)-1;if(!(e&r))D+=ldexp(1,-j);if(!(e&b))D-=ldexp(1,-j);}if(fabs(D)>bd)bd=fabs(D),bx=x,bs=D;}left&=~(1u<<bx);if(bs>0)r|=1u<<bx;else b|=1u<<bx;}
  int m=0;for(U e:E)m+=(e&~b)==0||(e&~r)==0;sg+=m;}
  printf("k=%d E min=%.3f  adaptive greedy=%.3f\n",k,sm/N,sg/N);}}
