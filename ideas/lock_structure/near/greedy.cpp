// compares colouring strategies on pair-covering-ish hypergraphs: v vertices, 37 edges
#include <bits/stdc++.h>
using namespace std; typedef unsigned U; mt19937_64 R(1);
int v,K=37; vector<U> E;
double cost(){ // sum over pairs of C(codeg-1)^2-like: minimise pair repetition, want all covered
 static int c[32][32]; memset(c,0,sizeof c); for(U e:E)for(int a=0;a<v;a++)if(e>>a&1)for(int b=a+1;b<v;b++)if(e>>b&1)c[a][b]++;
 double s=0;for(int a=0;a<v;a++)for(int b=a+1;b<v;b++)s+=c[a][b]==0?3:(c[a][b]-1)*(c[a][b]-1);return s;}
int main(int n,char**A){ v=atoi(A[1]); int its=atoi(A[2]);
 auto rnd=[&]{U e=0;while(__builtin_popcount(e)<5)e|=1u<<(R()%v);return e;};
 for(int i=0;i<K;i++)E.push_back(rnd());
 double c=cost(),T=2; for(int i=0;i<its;i++){T=2.0*(1-i/(double)its)+.05;int k=R()%K;U o=E[k];int a,b;do a=R()%v;while(!(o>>a&1));do b=R()%v;while(o>>b&1);E[k]=(o^(1u<<a))|(1u<<b);double d=cost();if(d<=c||exp((c-d)/T)*1e9>R()%1000000000)c=d;else E[k]=o;}
 int unc=0;for(int a=0;a<v;a++)for(int b=a+1;b<v;b++){bool q=0;for(U e:E)q|=(e>>a&1)&&(e>>b&1);unc+=!q;}
 int d[32]={};for(U e:E)for(int a=0;a<v;a++)d[a]+=e>>a&1; printf("v=%d cost %.0f uncovered %d deg:",v,c,unc);for(int a=0;a<v;a++)printf("%d ",d[a]);puts("");
 int N=100000; vector<int>p(v);iota(p.begin(),p.end(),0);
 double g1=0,g1b=0,s1=0,s1p=0,s2=0,s2p=0,trans=0,sz=0;
 for(int t=0;t<N;t++){shuffle(p.begin(),p.end(),R);
  U r=0,b=0;for(int x:p){bool bad=0;for(U e:E)if(e>>x&1&&((e&~(r|1u<<x))==0))bad=1;(bad?b:r)|=1u<<x;}
  int m=0;for(U e:E)m+=(e&~b)==0; g1+=m;g1b+=m>0;
  for(int mode=0;mode<2;mode++){ // sign-greedy with weights 2^-k ; mode1: adaptive choice of vertex with largest |D|
   U r=0,b=0;U left=(1u<<v)-1;for(int i=0;i<v;i++){int bx=-1;double bd=-1,bs=0;
     for(int q=0;q<(mode?v:1);q++){int x=mode?p[q]:p[i];if(!(left>>x&1))continue;double D=0;for(U e:E)if(e>>x&1){int k=__builtin_popcount(e&left)-1;if(!(e&r))D+=ldexp(1,-k);if(!(e&b))D-=ldexp(1,-k);}if(fabs(D)>bd)bd=fabs(D),bx=x,bs=D;}
     left&=~(1u<<bx);if(bs>0||(bs==0&&R()%2))r|=1u<<bx;else b|=1u<<bx;}
   int m=0;for(U e:E)m+=(e&~b)==0||(e&~r)==0;if(mode)s2+=m,s2p+=m>0;else s1+=m,s1p+=m>0;}
 }
 printf("redgreedy: E blue %.4f P %.4f | sign greedy E %.4f P %.4f | adaptive E %.4f P %.4f\n",g1/N,g1b/N,s1/N,s1p/N,s2/N,s2p/N);
}
