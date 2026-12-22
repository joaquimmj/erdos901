// own exhaustive minimum of p over admissible X, h=3, s=b.  long double-free: double filter on every X, exact __int128 where p < cur_min + margin.
// Different reduction from cover42: blue singles decreasing, X[8]>=X[0]; variable order = blue first; runtime monomial tables.
#include <cstdio>
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <cmath>
using namespace std; typedef __int128 L; typedef long long ll;
int h,N,K,s,b; ll D; int nm; struct M{vector<int>c;ll v;}; vector<M> ms;
int ord_[16]={9,10,12,8,0,11,13,14,15,1,2,3,4,5,6,7}, capv[16]={-1,0,1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1};
struct T{int j,e;}; vector<T> tab[16]; vector<vector<double>> co(17); int x[16];
int w[27][16],rr[27]; bool cov(int*X){for(int A=0;A<8;A++){bool o=false;for(int U=0;U<8;U++){if((U|A)==A&&X[U])o=true;if(!(U&A)&&X[8+U])o=true;}if(!o)return false;}return true;}
bool pairs(int*X){for(int i=0;i<27;i++){int t=0;for(int c=0;c<16;c++)t+=w[i][c]*X[c];if(t>rr[i])return false;}return true;}
double margin; L best=0,bestno3=0; bool has=false,has3=false; int bx[16],b3[16]; ll vis=0,cand=0,neg_i=0,neg_iii=0,neg_ok=0;
void ps(L a){ if(a<0){putchar('-');a=-a;} string z; do{z+=char('0'+(int)(a%10));a/=10;}while(a); reverse(z.begin(),z.end()); printf("%s",z.c_str()); }
L exact(int*X){L t=0;for(auto&m:ms){L a=m.v;for(int c:m.c)a*=X[c];t+=a;}return t;}
void look(double val){ int X[16]; for(int i=0;i<16;i++)X[ord_[i]]=x[i]; cand++; L e=exact(X); if(fabs((double)e-val)>margin){printf("MARGIN FAIL\n");exit(1);}
  bool c=cov(X); if(!c){neg_i+=e<0;return;} bool p=pairs(X); if(!p){neg_iii+=e<0; if(!has3||e<bestno3){has3=true;bestno3=e;copy(X,X+16,b3);}return;} neg_ok+=e<0; if(!has||e<best){has=true;best=e;copy(X,X+16,bx);} }
double thr;
void rec(int l,int rem){ int top=rem; if(capv[l]>=0)top=min(top,x[capv[l]]); const double*P=co[l].data();
  if(l==15){ vis+=top+1; for(int t=0;t<=top;t++){double r=(((P[4]*t+P[3])*t+P[2])*t+P[1])*t+P[0]; if(r<thr){x[l]=t;look(r);} } return; }
  double pw[5]; auto&Q=co[l+1]; int n=tab[l].size(); const T*tb=tab[l].data();
  for(int t=0;t<=top;t++){ pw[0]=1;for(int i=1;i<5;i++)pw[i]=pw[i-1]*t; fill(Q.begin(),Q.end(),0.0); double*q=Q.data();
    if(t==0){ for(int i=0;i<n;i++) if(!tb[i].e) q[tb[i].j]+=P[i]; } else for(int i=0;i<n;i++) q[tb[i].j]+=P[i]*pw[tb[i].e];
    x[l]=t; rec(l+1,rem-t); } }
int main(int c,char**a){ ifstream f(a[1]); f>>h>>N>>K>>s>>b>>D>>nm; if(h!=3||s!=b)return 2; double size=0;
  for(int i=0;i<nm;i++){int d;f>>d;M m;m.c.resize(d);for(int&z:m.c)f>>z;f>>m.v;ms.push_back(m);size+=fabs((double)m.v)*pow(N,d);}
  margin=size*1e-13; thr=margin+atof(a[2])*D;
  int k=0; for(int st=0;st<27;st++){int A=0,B=0,z=st;for(int t=0;t<3;t++){if(z%3==1)A|=1<<t;if(z%3==2)B|=1<<t;z/=3;}
    for(int U=0;U<8;U++){int fr=5-__builtin_popcount(U);int r1=fr+__builtin_popcount(U&A),b1=__builtin_popcount(U&B),r2=__builtin_popcount(U&A),b2=fr+__builtin_popcount(U&B);w[k][U]=6-r1*b1;w[k][8+U]=6-r2*b2;}
    rr[k++]=6*K-(s+__builtin_popcount(A))*(b+__builtin_popcount(B));}
  // monomials in remaining variables l..15 as exponent vectors
  vector<vector<vector<int>>> mon(17); vector<map<vector<int>,int>> idx(17);
  for(int l=0;l<=15;l++){ vector<int> e(16-l,0); auto go=[&](auto&g,int i,int left)->void{ if(i==16-l){idx[l][e]=mon[l].size();mon[l].push_back(e);return;} for(int t=0;t<=left;t++){e[i]=t;g(g,i+1,left-t);} e[i]=0;}; go(go,0,4); co[l].assign(mon[l].size(),0);}
  for(int l=0;l<15;l++) for(auto&e:mon[l]) tab[l].push_back({idx[l+1][vector<int>(e.begin()+1,e.end())],e[0]});
  int where[16];for(int i=0;i<16;i++)where[ord_[i]]=i; for(auto&m:ms){vector<int>e(16,0);for(int z:m.c)e[where[z]]++;co[0][idx[0][e]]+=m.v;}
  rec(0,N);
  printf("visited %lld cand %lld | p<0: not(i) %lld, (i) not(iii) %lld, admissible %lld | D %lld margin %.3g\n",vis,cand,neg_i,neg_iii,neg_ok,D,margin/D);
  if(has){printf(" min over admissible D*p = ");ps(best);printf(" p=%.6f at",(double)best/D);for(int i=0;i<16;i++)printf(" %d",bx[i]);puts("");} else puts(" no admissible X below threshold");
  if(has3){printf(" min over (i),(ii) not (iii) D*p = ");ps(bestno3);printf(" p=%.6f at",(double)bestno3/D);for(int i=0;i<16;i++)printf(" %d",b3[i]);puts("");}
}
