// Greedy with an optimal window: (a) END: greedy on the first v-s positions, the last s vertices coloured optimally;
// (b) START: every colouring of the first s vertices is tried, then greedy on the rest; success if one of them succeeds.
// usage: sim5 v K nH trials seed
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
vector<int> ord; 
U greedy(int from,U red,U done){ for(int i=from;i<v;i++){U x=1u<<ord[i]; bool cr=false; for(U e:E) if((e&x)&&((e&~x)&~red)==0){cr=true;break;} if(!cr)red|=x;} return red;}
bool ok(U red){ U blue=((1u<<v)-1)&~red; for(U e:E) if((e&red)==e||(e&blue)==e) return false; return true;}
int main(int ac,char**av){ v=atoi(av[1]);K=atoi(av[2]);int nH=atoi(av[3]),tr=atoi(av[4]); rng.seed(atoi(av[5])); ord.resize(v);
  int h=0; while(h<nH){ if(!cover())continue; h++; vector<double> A(8,0),B(8,0);
    for(int q=0;q<tr;q++){ for(int i=0;i<v;i++)ord[i]=i; shuffle(ord.begin(),ord.end(),rng);
      for(int s=0;s<8;s++){ // END
        U red=0; for(int i=0;i<v-s;i++){U x=1u<<ord[i]; bool cr=false; for(U e:E) if((e&x)&&((e&~x)&~red)==0){cr=true;break;} if(!cr)red|=x;}
        bool any=false; for(int m=0;m<(1<<s)&&!any;m++){ U r=red; for(int i=0;i<s;i++) if(m>>i&1) r|=1u<<ord[v-s+i]; if(ok(r))any=true;} A[s]+=!any;
        any=false; for(int m=0;m<(1<<s)&&!any;m++){ U r=0; for(int i=0;i<s;i++) if(m>>i&1) r|=1u<<ord[i]; if(ok(greedy(s,r,0)))any=true;} B[s]+=!any; } }
    printf("H%d  P(fail) s=0..7  END:",h); for(int s=0;s<8;s++)printf(" %.4f",A[s]/tr); printf("\n     START:"); for(int s=0;s<8;s++)printf(" %.4f",B[s]/tr); puts(""); fflush(stdout);}
}
