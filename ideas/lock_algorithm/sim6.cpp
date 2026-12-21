// Root lookahead: x = first vertex of the order.  Run R: x red then greedy (= plain greedy).  Run B: x blue then greedy.
// Prints P(R fails), P(B fails), P(both), and the local certificate counts (first vertex i of the blue edge g, i last of an edge
// meeting g in i, second vertex of g last of an edge meeting g only there): F2R (plain), F2B (run B: forcing edges avoid x, x in g is free).
// Also the counts restricted to the vertex degree of x (rows: deg(x)).   usage: sim6 v K nH trials seed
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <random>
using namespace std; typedef unsigned U; int v,K,n=5; mt19937_64 rng; vector<U> E;
bool cover(){ E.clear(); vector<int> cov(v*v,0),deg(v,0);
  auto add=[&](U e){E.push_back(e); for(int a=0;a<v;a++)if(e>>a&1){deg[a]++; for(int b=0;b<v;b++)if(b!=a&&(e>>b&1))cov[a*v+b]++;}};
  while((int)E.size()<K){ U best=0; double bs=-1e9;
    for(int t=0;t<400;t++){ vector<int> p(v); for(int i=0;i<v;i++)p[i]=i; shuffle(p.begin(),p.end(),rng); U e=0; for(int i=0;i<n;i++)e|=1u<<p[i];
      double s=0; for(int a=0;a<v;a++)if(e>>a&1){ s-=0.3*deg[a]; for(int b=a+1;b<v;b++)if(e>>b&1)s+=cov[a*v+b]==0?1:-0.5*cov[a*v+b];} s+=0.01*(rng()%100);
      if(s>bs){bs=s;best=e;} } add(best); }
  for(int a=0;a<v;a++)for(int b=a+1;b<v;b++)if(!cov[a*v+b])return false; return true;}
vector<int> ord,pos;
U greedy(U red0,U blue0){ U red=red0; for(int i=0;i<v;i++){ U x=1u<<ord[i]; if((red0|blue0)&x)continue; bool cr=false; for(U e:E) if((e&x)&&((e&~x)&~red)==0){cr=true;break;} if(!cr)red|=x;} return red;}
bool ok(U red){ U blue=((1u<<v)-1)&~red; for(U e:E) if((e&red)==e||(e&blue)==e) return false; return true;}
int main(int ac,char**av){ v=atoi(av[1]);K=atoi(av[2]);int nH=atoi(av[3]),tr=atoi(av[4]); rng.seed(atoi(av[5])); ord.resize(v);pos.resize(v);
  int h=0; while(h<nH){ if(!cover())continue; h++; double fR=0,fB=0,fRB=0,cR=0,cB=0,cBoth=0;
    for(int q=0;q<tr;q++){ for(int i=0;i<v;i++)ord[i]=i; shuffle(ord.begin(),ord.end(),rng); for(int i=0;i<v;i++)pos[ord[i]]=i; int x=ord[0]; U X=1u<<x;
      bool a=!ok(greedy(X,0)), b=!ok(greedy(0,X)); fR+=a; fB+=b; fRB+=a&&b;
      vector<int> last(K); for(int j=0;j<K;j++){int mx=-1; for(int u=0;u<v;u++)if((E[j]>>u&1)&&pos[u]>mx){mx=pos[u];last[j]=u;}}
      auto forced=[&](int y,U g,bool avoid){ for(int m=0;m<K;m++) if(last[m]==y&&(E[m]&g)==(1u<<y)&&!(avoid&&(E[m]&X))) return true; return false; };
      vector<char> R(v,0),B(v,0);
      for(int j=0;j<K;j++){ U g=E[j]; int vs[5],c=0; for(int u=0;u<v;u++)if(g>>u&1)vs[c++]=u; sort(vs,vs+5,[&](int p1,int p2){return pos[p1]<pos[p2];});
        if(!(g&X)){ if(forced(vs[0],g,false)&&forced(vs[1],g,false))R[vs[0]]=1; if(forced(vs[0],g,true)&&forced(vs[1],g,true))B[vs[0]]=1; }
        else { if(forced(vs[1],g,true)&&forced(vs[2],g,true))B[vs[1]]=1; } }
      for(int u=0;u<v;u++){cR+=R[u];cB+=B[u];} cBoth+=0; }
    printf("H%d  P(R fails) %.4f  P(B fails) %.4f  P(both) %.4f   certificates F2R %.4f  F2B %.4f\n",h,fR/tr,fB/tr,fRB/tr,cR/tr,cB/tr); fflush(stdout);}
}
