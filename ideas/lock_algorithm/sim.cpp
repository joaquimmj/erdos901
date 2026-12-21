// Typical near-regular pair-covering 5-uniform hypergraphs with K edges on v vertices: failure probabilities of colouring
// algorithms and the expected values of their local union bounds.  usage: sim v K nH trials seed
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <random>
#include <functional>
using namespace std; typedef unsigned U; int v,K,n=5; mt19937_64 rng;
vector<U> E;
bool cover(){ // random pair covering, then fill to K edges, near regular
  E.clear(); vector<int> cov(v*v,0),deg(v,0);
  auto add=[&](U e){E.push_back(e); for(int a=0;a<v;a++)if(e>>a&1){deg[a]++; for(int b=0;b<v;b++)if(b!=a&&(e>>b&1))cov[a*v+b]++;}};
  while((int)E.size()<K){ // pick best of random candidates: new pairs covered, low degree
    U best=0; double bs=-1e9;
    for(int t=0;t<400;t++){ vector<int> p(v); for(int i=0;i<v;i++)p[i]=i; shuffle(p.begin(),p.end(),rng); U e=0; for(int i=0;i<n;i++)e|=1u<<p[i];
      double s=0; for(int a=0;a<v;a++)if(e>>a&1){ s-=0.3*deg[a]; for(int b=a+1;b<v;b++)if(e>>b&1)s+=cov[a*v+b]==0?1:-0.5*cov[a*v+b];} s+=0.01*(rng()%100);
      if(s>bs){bs=s;best=e;} }
    add(best); }
  for(int a=0;a<v;a++)for(int b=a+1;b<v;b++)if(!cov[a*v+b])return false; return true;}
bool col2(){ // exact: exists colouring with no mono edge (v<=25: brute force with fixing vertex 0 red, pruning by Gray? use simple DFS)
  vector<int> c(v,-1); 
  // DFS in order 0..v-1 checking edges whose max vertex is current
  vector<vector<U>> byMax(v); for(U e:E){int m=31-__builtin_clz(e); byMax[m].push_back(e);}
  U red=0,blue=0; 
  function<bool(int)> go=[&](int i)->bool{ if(i==v)return true; for(int col=0;col<2;col++){ if(i==0&&col)break; U r=red,b=blue; if(col)b|=1u<<i; else r|=1u<<i; bool ok=true; for(U e:byMax[i]) if((e&r)==e||(e&b)==e){ok=false;break;} if(!ok)continue; U sr=red,sb=blue; red=r;blue=b; if(go(i+1))return true; red=sr;blue=sb;} return false;};
  return go(0);}
#include <functional>
int main(int ac,char**av){ v=atoi(av[1]);K=atoi(av[2]);int nH=atoi(av[3]),tr=atoi(av[4]); rng.seed(atoi(av[5]));
  printf("v %d K %d\n",v,K);
  double S[16]={0}; int h=0,tries=0;
  while(h<nH){ tries++; if(!cover())continue; bool c2=col2(); h++;
    double crit=0,gf=0,blue=0,blueL=0,best2=0,thr=0; vector<double> win(8,0);
    vector<int> pos(v),ord(v);
    for(int t=0;t<tr;t++){
      for(int i=0;i<v;i++)ord[i]=i; shuffle(ord.begin(),ord.end(),rng); for(int i=0;i<v;i++)pos[ord[i]]=i;
      // greedy
      U red=0; for(int i=0;i<v;i++){U x=1u<<ord[i]; bool comp=false; for(U e:E) if((e&x)&&((e&~x)&~red)==0){comp=true;break;} if(!comp)red|=x;}
      U blueS=((1u<<v)-1)&~red; bool fail=false; for(U e:E) if((e&blueS)==e){fail=true;break;} gf+=fail;
      // critical points: u last of an edge and first of an edge
      vector<int> la(v,0),fi(v,0); for(U e:E){int mx=-1,mn=99,ux=0,un=0; for(int a=0;a<v;a++)if(e>>a&1){if(pos[a]>mx){mx=pos[a];ux=a;} if(pos[a]<mn){mn=pos[a];un=a;}} la[ux]++;fi[un]++;}
      for(int a=0;a<v;a++)crit+=(la[a]&&fi[a]);
      // all-blue bound (blue2 style): pivot i first of g, a_i>=1, second vertex q of g is last of some edge (any)
      for(int a=0;a<v;a++){ if(!la[a])continue; bool ok=false,okL=false; for(U g:E){ int mn=99,un=-1,q=-1,mq=99; for(int b=0;b<v;b++)if(g>>b&1){if(pos[b]<mn){mn=pos[b];un=b;}} if(un!=a)continue; for(int b=0;b<v;b++)if((g>>b&1)&&b!=a&&pos[b]<mq){mq=pos[b];q=b;}
          if(la[q])ok=true; for(U e:E){ // last at q avoiding a
            int mx=-1,ux=0; for(int b=0;b<v;b++)if(e>>b&1)if(pos[b]>mx){mx=pos[b];ux=b;} if(ux==q&&!(e>>a&1))okL=true;} }
        blue+=ok; blueL+=okL; }
      // optimal window: first s vertices of the order chosen optimally, the rest balanced random (red = positions s..s+k-1)
      for(int s=0;s<8;s++){ int k=(v-s)/2; U R=0; for(int i=s;i<s+k;i++)R|=1u<<ord[i]; U B=((1u<<v)-1)&~R; for(int i=0;i<s;i++)B&=~(1u<<ord[i]);
        bool allfail=true; for(int m=0;m<(1<<s)&&allfail;m++){ U r=R,b=B; for(int i=0;i<s;i++) if(m>>i&1)r|=1u<<ord[i]; else b|=1u<<ord[i]; bool f=false; for(U e:E) if((e&r)==e||(e&b)==e){f=true;break;} if(!f)allfail=false;}
        win[s]+=allfail; }
    }
    printf("H%d 2col=%d  greedyfail %.4f  E#crit %.4f  E#blue(l) %.4f  E#blue(l') %.4f  window s=0..7:",h,c2,gf/tr,crit/tr,blue/tr,blueL/tr); for(int s=0;s<8;s++)printf(" %.4f",win[s]/tr); puts(""); fflush(stdout);
  }
}
