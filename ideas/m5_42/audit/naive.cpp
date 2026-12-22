// p(X) >= 0 on covering X, total <= N, naive: every X whose support has <= smax classes, all monomials evaluated in __int128, covering decided from the definition
#include <cstdio>
#include <iostream>
#include <vector>
#include <string>
using namespace std; typedef __int128 L;
int h,N,nm,smax,nc; struct M{int d,c[4];L p;}; vector<M> m; int x[16]; long long cov_=0,all_=0,neg=0; L mn=0; bool have=false; int arg[16];
bool covers(){for(int A=0;A<1<<h;A++){bool ok=false;for(int U=0;U<1<<h;U++)if((x[U]&&!(U&~A))||(x[(1<<h)+U]&&!(U&A)))ok=true;if(!ok)return false;}return true;}
void rec(int i,int rem,int left,bool cv){if(i==nc){all_++;if(!covers())return;cov_++;L s=0;for(auto&q:m){L t=q.p;for(int j=0;j<q.d;j++)t*=x[q.c[j]];s+=t;}
 if(s<0)neg++;if(!have||s<mn){mn=s;have=true;for(int j=0;j<nc;j++)arg[j]=x[j];}return;}
 for(int t=0;t<=(left?rem:0);t++){x[i]=t;rec(i+1,rem-t,left-(t>0),cv);}x[i]=0;}
int main(){cin>>h>>N>>nm>>smax;nc=2<<h;for(int i=0;i<nm;i++){M q;cin>>q.d;for(int j=0;j<q.d;j++)cin>>q.c[j];string s;cin>>s;L r=0;size_t k=s[0]=='-';for(;k<s.size();k++)r=r*10+(s[k]-'0');q.p=s[0]=='-'?-r:r;m.push_back(q);}
 rec(0,N,smax,0);printf("h=%d N=%d support<=%d: X %lld covering %lld negative %lld min %.6g at",h,N,smax,all_,cov_,neg,(double)mn);for(int j=0;j<nc;j++)printf(" %d",arg[j]);puts("");}
