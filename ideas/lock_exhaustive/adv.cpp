// Adversary: maximise U = r*P5(n) + P(balanced colouring of V\T does not extend to T) over all families of K 5-sets with T={0..t-1},
// deg(x_i) = d_i, every pair of T covered.  Bit-sliced over a sample of balanced colourings.  U<1 for every admissible family => contradiction.
// usage: adv v K secs seed d_1 ... d_t      g++ -O3 -march=x86-64-v3 adv.cpp -o adv
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <random>
#include <chrono>
#include <cmath>
#include <algorithm>
using namespace std; typedef uint32_t u; typedef uint64_t w64; int v,K,t,n; vector<int> dg; mt19937 R;
double C(int a,int b){ if(b<0||b>a)return 0; double r=1; for(int i=0;i<b;i++)r=r*(a-i)/(i+1); return r; }
struct Sam{ int W; vector<vector<w64>> P; Sam(int w):W(w),P(v,vector<w64>(w,0)){ vector<int> I; for(int i=t;i<v;i++)I.push_back(i); for(long s=0;s<64L*W;s++){ int h=n/2; for(int a=0;a<h;a++){swap(I[a],I[a+R()%(n-a)]);P[I[a]][s>>6]|=1ull<<(s&63);} } }
 double nonext(const vector<u>&H){ static vector<w64> red,blu,all,bad; int M=1<<t; long c=0; const int B=64; w64 A[32][64]; vector<pair<int,vector<int>>> F; for(u e:H){int m=e&(M-1); if(!m)continue; vector<int> q; for(int i=t;i<v;i++)if(e>>i&1)q.push_back(i); F.push_back({m,q});}
  for(int o=0;o<W;o+=B){ for(int r=0;r<M;r++)for(int k=0;k<B;k++)A[r][k]=0; for(auto&f:F){ w64 x[64],y[64]; for(int k=0;k<B;k++){x[k]=~0ull;y[k]=0;} for(int q:f.second){const w64*p=&P[q][o]; for(int k=0;k<B;k++){x[k]&=p[k];y[k]|=p[k];}} for(int r=0;r<M;r++){ if((f.first&~r)==0)for(int k=0;k<B;k++)A[r][k]|=x[k]; if((f.first&r)==0)for(int k=0;k<B;k++)A[r][k]|=~y[k]; } }
   for(int k=0;k<B;k++){w64 z=~0ull; for(int r=0;r<M;r++)z&=A[r][k]; c+=__builtin_popcountll(z);} } return (double)c/(64.*W); } };
int main(int ac,char**av){ v=atoi(av[1]);K=atoi(av[2]);double S=atof(av[3]);R.seed(atoi(av[4])); for(int i=5;i<ac;i++)dg.push_back(atoi(av[i])); t=dg.size(); int cd=getenv("COD")?atoi(getenv("COD")):0; n=v-t; double p5=(C(n/2,5)+C(n-n/2,5))/C(n,5); Sam sm(320);
 int RF=getenv("RFIX")?atoi(getenv("RFIX")):-1; // RFIX=r: only the number r of edges missing T is imposed (and pair cover of T); degrees ignored
 auto pen=[&](const vector<u>&H){ int q=0; if(RF>=0){int r=0;for(u e:H)r+=!(e&((1u<<t)-1));q=abs(r-RF);} else for(int i=0;i<t;i++){int d=0;for(u e:H)d+=e>>i&1;q+=abs(d-dg[i]);} for(int i=0;i<t;i++)for(int j=0;j<i;j++){int c=0;for(u e:H)c+=(e>>i&1)&&(e>>j&1); q+=cd?abs(c-cd):!c;} return q; };
 auto res=[&](const vector<u>&H){int r=0;for(u e:H)r+=!(e&((1u<<t)-1));return r;};
 vector<u> H(K); for(auto&e:H)while(__builtin_popcount(e)<5)e|=1u<<(R()%v); auto val=[&](const vector<u>&H){return res(H)*p5+sm.nonext(H)-.08*pen(H);}; double f=val(H),best=-9; vector<u> BH=H; long it=0; auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; double e=0;
 while((e=el())<S){ it++; double tp=.01*(1-e/S)*(1-e/S)+1e-5; auto N=H; int i=R()%K; if(!(N[i]&((1u<<t)-1))&&R()%4)continue; int rep=1+(R()%3==0); while(rep--){ u a,b; do a=1u<<(R()%v); while(!(N[i]&a)); do b=1u<<(R()%v); while(N[i]&b); N[i]^=a^b; if(rep)i=R()%K; }
  auto s=N; sort(s.begin(),s.end()); bool dup=false; for(int j=1;j<K;j++)if(s[j]==s[j-1]&&(s[j]&((1u<<t)-1)))dup=true; if(dup)continue;
  double g=val(N); if(g>=f||exp((g-f)/tp)*4294967296.>R()){H=N;f=g;} if(f>best&&!pen(H)){best=f;BH=H;} }
 Sam big(16384); double pe=big.nonext(BH); printf("v %d d",v); for(int d:dg)printf(" %d",d); printf(" r %d nonext %.4f  max U %.4f (pen %d, it %ld)  F:",res(BH),pe,res(BH)*p5+pe,pen(BH),it); for(u e:BH)if(e&((1u<<t)-1)){printf(" ");for(int i=0;i<v;i++)if(e>>i&1)printf("%d.",i);} puts(""); }
