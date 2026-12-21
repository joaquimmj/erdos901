// Two-phase greedy TP(t): positions < t: red unless it completes a red edge; positions >= t: blue unless it completes a blue edge.
// Typical pair-covering hypergraphs (as sim.cpp).  Prints P(fail) and the expected numbers of the local certificates:
//  C1 = #u<t (2-chain inside phase 1: u last of an edge, first of an edge contained in [u,t))
//  L0 = #w>=t with r last at w, r-w in phase 1 and b last at w, b-w in [t,w)       (positional lock, 2 edges)
//  L  = #w>=t which are locks in the final colouring (r-w red, b-w blue)            (exact local event)
//  usage: sim2 v K nH trials seed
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
int main(int ac,char**av){ v=atoi(av[1]);K=atoi(av[2]);int nH=atoi(av[3]),tr=atoi(av[4]); rng.seed(atoi(av[5]));
  int h=0; while(h<nH){ if(!cover())continue; h++; printf("H%d\n",h);
    for(int t=v/4;t<=v;t+= (t<v? 1:1)){ if(t%2&&t<v)continue; double fail=0,c1=0,l0=0,l=0,fr=0,X1=0,Xr=0,Xb=0,Xrb=0,c1s=0; vector<int> ord(v),pos(v);
      for(int q=0;q<tr;q++){ for(int i=0;i<v;i++)ord[i]=i; shuffle(ord.begin(),ord.end(),rng); for(int i=0;i<v;i++)pos[ord[i]]=i;
        U red=0,blue=0; vector<int> last(E.size());
        for(size_t j=0;j<E.size();j++){int mx=-1; for(int a=0;a<v;a++)if((E[j]>>a&1)&&pos[a]>mx){mx=pos[a];last[j]=a;}}
        for(int i=0;i<v;i++){ U x=1u<<ord[i]; bool cr=false,cb=false; for(U e:E) if(e&x){ if(((e&~x)&~red)==0)cr=true; if(((e&~x)&~blue)==0)cb=true; }
          if(i<t){ if(cr)blue|=x; else red|=x; } else { if(cb)red|=x; else blue|=x; } }
        bool f=false,fred=false; for(U e:E){ if((e&red)==e){f=true;fred=true;} if((e&blue)==e)f=true;} fail+=f; fr+=fred;
        U P1=0; for(int i=0;i<t;i++)P1|=1u<<ord[i];
        for(int u=0;u<v;u++){ int pu=pos[u]; if(pu<t){ bool A=false,B=false; for(size_t j=0;j<E.size();j++){U e=E[j]; if(!(e>>u&1))continue; if(last[j]==u)A=true; bool first=true,inside=true; for(int a=0;a<v;a++)if(e>>a&1){ if(pos[a]<pu)first=false; if(pos[a]>=t)inside=false;} if(first&&inside)B=true;} c1+=A&&B; }
          else { bool r0=false,b0=false,rr=false,bb=false; for(size_t j=0;j<E.size();j++){ if(last[j]!=u)continue; U o=E[j]&~(1u<<u); if((o&P1)==o)r0=true; if((o&~P1)==o)b0=true; if((o&red)==o)rr=true; if((o&blue)==o)bb=true;}
            l0+=r0&&b0; l+=rr&&bb;
            // relaxed: r-side ok if r-w in ph1, or its first ph2 vertex z (<w) is last of an edge meeting r only in z
            //          b-side ok if b-w in ph2, or its first vertex y (in ph1) is last of an edge meeting b only in y
            bool R=false,Bq=false;
            for(size_t j=0;j<E.size();j++){ if(last[j]!=u)continue; U o=E[j]&~(1u<<u);
              if((o&P1)==o)R=true; else { int z=-1,pz=99; for(int a=0;a<v;a++)if((o>>a&1)&&!(P1>>a&1)&&pos[a]<pz){pz=pos[a];z=a;}
                for(size_t k=0;k<E.size();k++) if(last[k]==z && (E[k]&E[j])==(1u<<z)) R=true; }
              if((o&~P1)==o)Bq=true; else { int y=-1,py=99; for(int a=0;a<v;a++)if((o>>a&1)&&pos[a]<py){py=pos[a];y=a;}
                for(size_t k=0;k<E.size();k++) if(last[k]==y && (E[k]&E[j])==(1u<<y)) Bq=true; } }
            Xr+=R; Xb+=Bq; Xrb+=R&&Bq; }
          if(pu<t){ // blue2-style for the phase-1 chain: u last of an edge, g first at u inside phase 1, second vertex q of g last of an edge avoiding u
            bool A=false,ok=false; for(size_t j=0;j<E.size();j++) if(E[j]>>u&1 && last[j]==u)A=true;
            if(A) for(size_t j=0;j<E.size();j++){U g=E[j]; if(!(g>>u&1))continue; bool first=true,inside=true; int q=-1,pq=99; for(int a=0;a<v;a++)if(g>>a&1){ if(pos[a]<pu)first=false; if(pos[a]>=t)inside=false; if(a!=u&&pos[a]<pq){pq=pos[a];q=a;}}
              if(!first||!inside)continue; for(size_t k=0;k<E.size();k++) if(last[k]==q && !(E[k]>>u&1)) ok=true; }
            c1s+=ok; } } }
      printf("  t %2d  P(fail) %.4f (red edge %.4f)  E#C1 %.4f  E#L0 %.4f  E#L %.4f   C1+L %.4f | relaxed: R %.3f B %.3f RB %.4f  C1' %.4f  BOUND C1'+RB %.4f\n",t,fail/tr,fr/tr,c1/tr,l0/tr,l/tr,(c1+l)/tr,Xr/tr,Xb/tr,Xrb/tr,c1s/tr,(c1s+Xrb)/tr); fflush(stdout); } }
}
