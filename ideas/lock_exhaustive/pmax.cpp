// Hill climbing on p(L) = P(balanced colouring of n points has both a red and a blue block of L), L = d distinct 4-sets.
// usage: pmax n d seconds seed cover(0/1)      g++ -O3 -march=x86-64-v3 pmax.cpp -o pmax
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <random>
#include <chrono>
#include <cmath>
#include <algorithm>
using namespace std; typedef uint32_t u; int n,d; vector<u> Bal; u full;
double pr(const vector<u>&L){ long c=0; for(u s:Bal){ int r=0,b=0; for(u m:L){ r|=((m&~s)==0); b|=((m&s)==0);} c+=r&b; } return (double)c/Bal.size(); }
int main(int ac,char**av){ n=atoi(av[1]);d=atoi(av[2]);double T=atof(av[3]);mt19937 R(atoi(av[4]));int cov=atoi(av[5]); full=(1u<<n)-1;
 vector<u> all; for(u s=0;s<(1u<<(n-1));s++){int p=__builtin_popcount(s);if(p==n/2||p==n-n/2)all.push_back(s);} shuffle(all.begin(),all.end(),R); Bal=all; if(Bal.size()>40000)Bal.resize(40000);
 auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 auto rnd=[&]{u m=0;while(__builtin_popcount(m)<4)m|=1u<<(R()%n);return m;}; auto unc=[&](const vector<u>&L){u q=0;for(u m:L)q|=m;return cov?n-__builtin_popcount(q):0;};
 vector<u> L; while((int)L.size()<d)L.push_back(rnd()); double f=pr(L)-.02*unc(L),best=-1; vector<u> BL; long it=0;
 while(el()<T){ it++; double temp=.004*(1-el()/T)+1e-5; auto N=L; int i=R()%d; if(R()%4==0)N[i]=rnd(); else {u a,b;do{a=1u<<(R()%n);}while(!(N[i]&a));do{b=1u<<(R()%n);}while(N[i]&b);N[i]^=a^b;} bool dup=false;for(int j=0;j<d;j++)if(j!=i&&N[j]==N[i])dup=true; if(dup)continue;
  double g=pr(N)-.02*unc(N); if(g>=f||exp((g-f)/temp)*4294967296.>R()){L=N;f=g;} if(f>best&&!unc(L)){best=f;BL=L;} }
 Bal=all; int D=0; for(int i=0;i<d;i++)for(int j=0;j<i;j++)D+=!(BL[i]&BL[j]); printf("n %d d %d p %.4f disjoint pairs %d it %ld : ",n,d,pr(BL),D,it); for(u m:BL){for(int k=0;k<n;k++)if(m>>k&1)printf("%d.",k);printf(" ");} puts(""); }
