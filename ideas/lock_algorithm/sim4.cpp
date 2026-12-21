// Greedy (red unless it completes a red edge).  Failure <=> blue edge g ; compare two local certificates (positional relaxations):
//  first-vertex pivot  F_k: #i with some g first at i whose first k vertices are each 'forced' (last of an edge meeting g only there)
//  last-vertex  pivot  L_k: #w with some g last at w, w last of an edge r with r&g={w} (the lock), and the first k-1 vertices of g forced
//  (L_k uses k+1 edges, F_k uses k+1 edges).  Also P(fail) and E#locks (exact, with colours).  usage: sim4 v K nH trials seed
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
  int h=0; while(h<nH){ if(!cover())continue; h++;
    vector<double> F(6,0),L(6,0); double fail=0,lk=0; vector<int> ord(v),pos(v),last(K);
    for(int q=0;q<tr;q++){ for(int i=0;i<v;i++)ord[i]=i; shuffle(ord.begin(),ord.end(),rng); for(int i=0;i<v;i++)pos[ord[i]]=i;
      for(int j=0;j<K;j++){int mx=-1; for(int a=0;a<v;a++)if((E[j]>>a&1)&&pos[a]>mx){mx=pos[a];last[j]=a;}}
      U red=0; int nl=0; for(int i=0;i<v;i++){U x=1u<<ord[i]; bool cr=false,cb=false; for(U e:E) if(e&x){ if(((e&~x)&~red)==0)cr=true; if(((e&~x)&~(~red&((1u<<ord[i])-0)))==0){} } if(!cr)red|=x; }
      U blue=((1u<<v)-1)&~red; bool f=false; for(U e:E) if((e&blue)==e)f=true; fail+=f;
      // exact locks: w last of g, g-w blue, w last of r, r-w red
      for(int w=0;w<v;w++){ bool B=false,R=false; for(int j=0;j<K;j++) if(last[j]==w){ U o=E[j]&~(1u<<w); if((o&blue)==o)B=true; if((o&red)==o)R=true;} lk+=B&&R; }
      auto forced=[&](int y,U g){ for(int m=0;m<K;m++) if(last[m]==y&&(E[m]&g)==(1u<<y)) return true; return false; };
      vector<int> bestF(v,0),bestL(v,0);
      for(int j=0;j<K;j++){ U g=E[j]; int vs[5],c=0; for(int a=0;a<v;a++)if(g>>a&1)vs[c++]=a; sort(vs,vs+5,[&](int a,int b){return pos[a]<pos[b];});
        int k=0; while(k<5&&forced(vs[k],g))k++; bestF[vs[0]]=max(bestF[vs[0]],k);            // first k vertices forced
        int w=vs[4]; if(forced(w,g)){ int kk=1; int t=0; while(t<4&&forced(vs[t],g)){t++;kk++;} bestL[w]=max(bestL[w],kk);} }
      for(int a=0;a<v;a++){ for(int k=1;k<=5;k++){ F[k]+=bestF[a]>=k; L[k]+=bestL[a]>=k; } } }
    printf("H%d P(fail) %.4f  E#locks %.4f\n  first-pivot F_k k=1..5:",h,fail/tr,lk/tr); for(int k=1;k<=5;k++)printf(" %.4f",F[k]/tr);
    printf("\n  last-pivot  L_k k=1..5:"); for(int k=1;k<=5;k++)printf(" %.4f",L[k]/tr); puts(""); fflush(stdout); }
}
