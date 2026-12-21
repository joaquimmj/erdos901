// Exhaustive pricing for a hard window of size s: all integer states x (m counts, total <= K) such that every colouring of the
// window fails; prints the `top` states with the most negative value of the cubic  sum_r w_r prod_{j in mono_r} x_j.
// stdin: s m K nmono ; m lines "c Z" (state = edges with trace Z on the window and the rest of colour c; Z=0: monochromatic outside) ;
// nmono lines "weight len idx..."
#include <cstdio>
#include <vector>
#include <algorithm>
using namespace std; int s,m,K,nm; vector<int> C_,Z_; vector<double> w; vector<vector<int>> mo; vector<int> x; vector<pair<double,vector<int>>> best; int top=300; long cnt=0;
vector<char> failT; vector<int> pu,pv; vector<vector<int>> fx; double cut=1e300;
void leaf2(){ // x[0..m-3] fixed: bivariate cubic in u=x[m-2], v=x[m-1]
  double c[4][4]={{0}}; for(int r=0;r<nm;r++){ double p=w[r]; for(int j:fx[r])p*=x[j]; c[pu[r]][pv[r]]+=p; }
  int used=0; for(int i=0;i<m-2;i++)used+=x[i]; int left=K-used; int sup=0; for(int i=0;i<m-2;i++)if(x[i])sup|=1<<i;
  for(int u=0;u<=left;u++)for(int v=0;u+v<=left;v++){ cnt++; int sp=sup|(u?1<<(m-2):0)|(v?1<<(m-1):0); if(!failT[sp])continue;
    double val=0,uu=1; for(int a=0;a<4;a++){ double vv=1; for(int b=0;a+b<4;b++){ val+=c[a][b]*uu*vv; vv*=v;} uu*=u; }
    if(val<cut||(int)best.size()<top){ x[m-2]=u;x[m-1]=v; best.push_back({val,x}); if((int)best.size()>=2*top){ nth_element(best.begin(),best.begin()+top,best.end(),[](auto&a,auto&b){return a.first<b.first;}); best.resize(top); cut=best.back().first; for(auto&q:best)cut=max(cut,q.first);} } }
  x[m-2]=x[m-1]=0;}
void rec(int i,int left){ if(i==m-2){leaf2();return;} for(int a=0;a<=left;a++){x[i]=a; rec(i+1,left-a);} x[i]=0;}
int main(){ if(scanf("%d %d %d %d",&s,&m,&K,&nm)!=4)return 1; C_.resize(m);Z_.resize(m); for(int i=0;i<m;i++)if(scanf("%d %d",&C_[i],&Z_[i])!=2)return 1; w.resize(nm);mo.resize(nm);
  for(int r=0;r<nm;r++){int l; if(scanf("%lf %d",&w[r],&l)!=2)return 1; mo[r].resize(l); for(auto&j:mo[r])if(scanf("%d",&j)!=1)return 1;}
  pu.assign(nm,0);pv.assign(nm,0);fx.resize(nm); for(int r=0;r<nm;r++)for(int j:mo[r]){ if(j==m-2)pu[r]++; else if(j==m-1)pv[r]++; else fx[r].push_back(j);}
  failT.assign(1<<m,0); for(int sp=0;sp<(1<<m);sp++){ bool all=true; for(int B=0;B<(1<<s)&&all;B++){ bool f=false; for(int i=0;i<m&&!f;i++) if(sp>>i&1) if(Z_[i]==0||(C_[i]==0&&(Z_[i]&~B)==0)||(C_[i]==1&&(Z_[i]&B)==0))f=true; if(!f)all=false;} failT[sp]=all;}
  x.assign(m,0); rec(0,K); sort(best.begin(),best.end(),[](auto&a,auto&b){return a.first<b.first;}); if((int)best.size()>top)best.resize(top);
  printf("%ld %zu\n",cnt,best.size()); for(auto&b:best){printf("%.12g",b.first); for(int a:b.second)printf(" %d",a); puts("");}}
