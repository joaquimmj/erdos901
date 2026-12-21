// Phi(T) = P(balanced colouring c of V\T is bad), bad = some edge avoiding T is monochromatic, or c does not extend to T;
// U(T) = r*P5(n) + P(c does not extend).  H not 2-colourable => P(bad)=1 => U(T) >= 1 for every T.
// stdin: v K then K edges; argv: tmax ; greedy+exchange choice of T for each size, objective U.   g++ -O3 -march=x86-64-v3 phi.cpp -o phi
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <random>
#include <algorithm>
using namespace std; typedef uint32_t u; int v,K; vector<u> H; mt19937 R(1);
double C(int a,int b){ if(b<0||b>a)return 0; double r=1; for(int i=0;i<b;i++)r=r*(a-i)/(i+1); return r; }
double U(u T,int samp,double*ext=0,int*res=0){ vector<int> W; for(int i=0;i<v;i++)if(!(T>>i&1))W.push_back(i); int n=W.size(),t=v-n; vector<u> F; int r=0; for(u e:H){if(e&T)F.push_back(e);else r++;}
 vector<int> TT; for(int i=0;i<v;i++)if(T>>i&1)TT.push_back(i); vector<u> col(1<<t,0); for(int c=0;c<(1<<t);c++)for(int j=0;j<t;j++)if(c>>j&1)col[c]|=1u<<TT[j];
 int q=__builtin_popcount(H[0]); double p5=(C(n/2,q)+C(n-n/2,q))/C(n,q); long bad=0,tot=0; auto test=[&](u S){ tot++; for(u c:col){u r=S|c; bool ok=true; for(u e:F){u z=e&r; if(!z||z==e){ok=false;break;}} if(ok)return;} bad++; };
 if(samp)for(int i=0;i<samp;i++){ for(int a=0;a<n/2;a++)swap(W[a],W[a+R()%(n-a)]); u S=0; for(int a=0;a<n/2;a++)S|=1u<<W[a]; test(S);} 
 else for(u s=(1u<<(n/2))-1;s<(1u<<n);){ u S=0; for(int a=0;a<n;a++)if(s>>a&1)S|=1u<<W[a]; test(S); u c=s&-s,q=s+c; s=(((q^s)>>2)/c)|q; }
 double pe=(double)bad/tot; if(ext)*ext=pe; if(res)*res=r; return r*p5+pe; }
int main(int ac,char**av){ int n0=0,tm=atoi(av[1]),sm=ac>2?atoi(av[2]):3000; while(scanf("%d%d",&v,&K)==2){n0=v; H.assign(K,0); int k; scanf("%d",&k); for(auto&e:H)for(int i=0;i<k;i++){int x;scanf("%d",&x);e|=1u<<x;}
  u T=0; for(int t=1;t<=tm;t++){ double b=9;u bt=0; for(int i=0;i<v;i++)if(!(T>>i&1)){double x=U(T|1u<<i,sm);if(x<b){b=x;bt=T|1u<<i;}} T=bt; double pe;int r; double x=U(T,n0<16?0:40000,&pe,&r); printf("t=%d r=%d nonext %.3f U=%.3f | ",t,r,pe,x);} puts(""); fflush(stdout);} }
