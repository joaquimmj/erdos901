// Own exact test of p(X)>=0 on (i),(ii),(iii) of SPEC42 3.6. Input: h K s b N nmono; then "deg c1..cdeg coef" (sorted monomials). args: sym prune part nparts
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <algorithm>
#include <iostream>
using namespace std;
 typedef long long ll; typedef unsigned long long ul;
int h,H,nv,K,s,b,N,sym,prune_,part,nparts; ll nodes=0; int ord[16]; int X[16];
struct Lv{ int nd; vector<int> src; vector<int> len; }; Lv lv[17]; vector<vector<vector<int>>> mons(18);
ul P[17][5000]; vector<array<int,16>> cf; vector<int> rhs; int S[17][32]; int cfT[16][32],rh[32]; int nc;
int geV[16],leV[16]; // X[v]<=X[geV[v]], X[v]>=X[leV[v]] with earlier vars
unsigned long long pts=0,neg=0,viol=0,adm_neg=0;
bool cover(){ for(int A=0;A<H;A++){ bool ok=false; for(int U=0;U<H&&!ok;U++){ if((U&~A)==0&&X[U])ok=true; if((U&A)==0&&X[H+U])ok=true;} if(!ok)return false;} return true; }
bool pairs(){ for(int i=0;i<nc;i++){int t=0;for(int c=0;c<nv;c++)t+=cf[i][c]*X[c]; if(t>rhs[i])return false;} return true; }
void bounds(int v,int rem,int&lo,int&hi){ lo=0;hi=rem; if(sym){ if(geV[v]>=0)hi=min(hi,X[geV[v]]); if(leV[v]>=0)lo=X[leV[v]]; } }
template<int n> inline void subst(const int*sr,const ul*p,ul a,ul*q){ // src[5*i+j]
  constexpr int d0=1,d1=d0+n,d2=d1+n*(n+1)/2,d3=d2+n*(n+1)*(n+2)/6,d4=d3+n*(n+1)*(n+2)*(n+3)/24;
  q[0]=(((p[sr[4]]*a+p[sr[3]])*a+p[sr[2]])*a+p[sr[1]])*a+p[sr[0]];
  for(int i=d0;i<d1;i++){const int*z=sr+5*i; q[i]=((p[z[3]]*a+p[z[2]])*a+p[z[1]])*a+p[z[0]];}
  for(int i=d1;i<d2;i++){const int*z=sr+5*i; q[i]=(p[z[2]]*a+p[z[1]])*a+p[z[0]];}
  for(int i=d2;i<d3;i++){const int*z=sr+5*i; q[i]=p[z[1]]*a+p[z[0]];}
  for(int i=d3;i<d4;i++) q[i]=p[sr[5*i]]; }
void leaf(int rem){ int va=ord[nv-2],vb=ord[nv-1]; ul*p=P[nv-2]; Lv&L=lv[nv-2]; int lo,hi; bounds(va,rem,lo,hi);
  for(int a=lo;a<=hi;a++){ X[va]=a; ul c[5]; subst<1>(L.src.data(),p,a,c);
    int l2,h2; bounds(vb,rem-a,l2,h2); if(l2)abort();
    ul d0=c[0],d1=c[1]+c[2]+c[3]+c[4],d2=2*c[2]+6*c[3]+14*c[4],d3=6*c[3]+36*c[4],d4=24*c[4]; ul acc=0;
    for(int q=0;q<=h2;q++){ acc|=d0; asm("":"+r"(d4)); d0+=d1;d1+=d2;d2+=d3;asm("":"+r"(d3)); d3+=d4; }
    pts+=h2+1;
    if((ll)acc<0) for(int q=0;q<=h2;q++){ ul t=(((c[4]*q+c[3])*q+c[2])*q+c[1])*q+c[0]; if((ll)t<0){ neg++; X[vb]=q; if(cover()&&pairs()){ if(viol++<3){printf("VIOLATION p=%lld X=",(ll)t);for(int i=0;i<nv;i++)printf("%d ",X[i]);puts("");} } } } } }
template<int n> __attribute__((noinline)) void rec(int rem){ // n variables left
  if constexpr(n==2){leaf(rem);} else {
  int l=nv-n; if(l==4){ if((nodes++)%nparts!=part)return; }
  int v=ord[l],lo,hi; bounds(v,rem,lo,hi); Lv&L=lv[l]; const int*z=cfT[v];
  for(int a=lo;a<=hi;a++){ X[v]=a; int bad=0; int*s0=S[l],*s1=S[l+1]; for(int i=0;i<28;i++){int q=s0[i]+z[i]*a; s1[i]=q; bad|=rh[i]-q;} if(prune_&&bad<0)break; // coefficients are >=0: larger a is bad too
    subst<n-1>(L.src.data(),P[l],a,P[l+1]); rec<n-1>(rem-a);} } }
int main(int c,char**v){ sym=atoi(v[1]);prune_=atoi(v[2]);part=atoi(v[3]);nparts=atoi(v[4]); int nm; cin>>h>>K>>s>>b>>N>>nm; H=1<<h;nv=2*H;
  for(int A=0;A<H;A++)for(int B=0;B<H;B++)if(!(A&B)){ array<int,16> r{}; for(int U=0;U<H;U++){ int u=__builtin_popcount(U),ua=__builtin_popcount(U&A),ub=__builtin_popcount(U&B); r[U]=6-(5-u+ua)*ub; r[H+U]=6-ua*(5-u+ub); if(r[U]<0||r[H+U]<0)abort(); } cf.push_back(r); rhs.push_back(6*K-(s+__builtin_popcount(A))*(b+__builtin_popcount(B))); } nc=cf.size(); for(int i=0;i<nc;i++){rh[i]=rhs[i];for(int c=0;c<nv;c++)cfT[c][i]=cf[i][c];}
  for(int i=0;i<16;i++)geV[i]=leV[i]=-1;
  vector<int> o; for(int t=0;t<h;t++){o.push_back(H+(1<<t)); if(t)geV[H+(1<<t)]=H+(1<<(t-1));} o.push_back(H-1);o.push_back(2*H-1); if(s==b)leV[2*H-1]=H-1; for(int i=0;i<nv;i++)if(find(o.begin(),o.end(),i)==o.end())o.push_back(i); for(int i=0;i<nv;i++)ord[i]=o[i];
  // monomials of level l: exponent vectors over ord[l..]
  vector<map<vector<int>,int>> id(nv+1); for(int l=0;l<=nv;l++){ int n=nv-l; vector<int> e(n,0); auto gen=[&](auto&&g,int i,int r)->void{ if(i==n){int k=id[l].size();id[l][e]=k;return;} for(int a=0;a<=r;a++){e[i]=a;g(g,i+1,r-a);} e[i]=0; }; gen(gen,0,4); vector<pair<int,vector<int>>> g; for(auto&kv:id[l]){int d=0;for(int x:kv.first)d+=x;g.push_back({d,kv.first});} sort(g.begin(),g.end()); for(size_t i=0;i<g.size();i++)id[l][g[i].second]=i; }
  // last level index must be the degree
  for(int l=0;l<nv;l++){ lv[l].nd=id[l+1].size(); lv[l].src.assign(5*lv[l].nd,-1); lv[l].len.assign(lv[l].nd,0); for(auto&kv:id[l+1]){ int dg=0;for(int x:kv.first)dg+=x; lv[l].len[kv.second]=5-dg; for(int j=0;j<=4-dg;j++){ vector<int> e; e.push_back(j); e.insert(e.end(),kv.first.begin(),kv.first.end()); lv[l].src[5*kv.second+j]=id[l].at(e);} } }
  for(int j=0;j<5;j++) if(id[nv-1].at({j})!=j) abort();
  if(id[0].size()>5000)abort(); int pos[16]; for(int i=0;i<nv;i++)pos[ord[i]]=i;
  for(int i=0;i<nm;i++){ int d; cin>>d; vector<int> e(nv,0); for(int j=0;j<d;j++){int x;cin>>x;e[pos[x]]++;} ll q;cin>>q; P[0][id[0].at(e)]+=(ul)q; } if(!cin)return 2;
  if(nv==16)rec<16>(N); else if(nv==8)rec<8>(N); else abort(); printf("done part %d/%d points %llu negative %llu violations %llu\n",part,nparts,pts,neg,viol); return viol?1:0; }
