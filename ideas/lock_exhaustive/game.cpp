// Matrix game: colourings (extendable for F) versus r-sets of the n free points.  tau = 1/value, value = min over distributions w on
// extendable colourings of max_e P_w(e monochromatic).  Optimistic multiplicative weights; ANY w gives a rigorous lower bound tau >= 1/max_e.
// stdin: many instances "n r t stop maxit nF" then nF lines "rootmask blockmask"; prints LB (best), UB, iterations, start LB
// g++ -O3 -march=x86-64-v3 -ffast-math game.cpp -o game
#include <cstdio>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <chrono>
using namespace std; typedef uint32_t u;
template<class T,class O>static inline void up(T*g,int n,O op){ for(int b=0;b<n;b++){u h=1u<<b; for(u s=0;s<(1u<<n);s+=2*h){T*a=g+s,*c=g+s+h; for(u t=0;t<h;t++)op(a[t],c[t]);}} }
int main(int ac,char**av){ double e1=ac>1?atof(av[1]):3,e2=ac>2?atof(av[2]):3; int n,r,t,mx,nF; double stop; while(scanf("%d%d%d%lf%d%d",&n,&r,&t,&stop,&mx,&nF)==6){ auto t0=chrono::steady_clock::now(); vector<uint8_t> bad(1u<<n,0);
 for(int i=0;i<nF;i++){u m,b;scanf("%u%u",&m,&b);bad[b]|=1<<(m-1);} up(bad.data(),n,[](uint8_t&a,uint8_t&c){c|=a;});
 vector<uint8_t> ok(1<<14,0); int M=(1<<t)-1; for(int i=0;i<(1<<14);i++)for(int q=0;q<=M&&!ok[i];q++){bool g=true; for(int m=1;m<=M;m++){if((m&~q)==0&&(i>>(m-1)&1))g=false; if((m&q)==0&&(i>>(m+6)&1))g=false;} if(g)ok[i]=1;}
 u full=(1u<<n)-1; vector<u> C,E; long eq=0; for(u s=0;s<(1u<<(n-1));s++){int p=__builtin_popcount(s); if(p<n/2-2||p>n-n/2+2)continue; bool q=(p==n/2||p==n-n/2); if(ok[bad[s]|bad[full^s]<<7]){C.push_back(s);} (void)q;}
 for(u s=0;s<=full;s++)if(__builtin_popcount(s)==r)E.push_back(s);
 if(C.empty()){printf("LB 0 UB 0 it 0 first 0 ext 0 0s none\n");fflush(stdout);continue;}
 size_t nc=C.size(),ne=E.size(); vector<float> g(1u<<n); vector<float> A(nc,0),B(ne,0),mc(nc,0),me(ne,0),Aw(nc,0),w(nc),x(ne),lw(nc,0),lx(ne,0); double LB=0,UB=1e9,first=0;
 // prior: concentrate on balanced colourings
 for(size_t i=0;i<nc;i++){int p=__builtin_popcount(C[i]); A[i]=(p==n/2||p==n-n/2)?0:-4.f;}
 double sc=1/0.032; int it=0; double W=0; vector<float> sme(ne,0),smc(nc,0);
 for(it=1;it<=mx;it++){ double eta=e1*sc;
  // mirror descent on log w for the soft maximum of the masses (temperature 1/beta), with momentum; x averaged for the upper bound
  float mxv=-1e30; for(size_t i=0;i<nc;i++)mxv=max(mxv,A[i]); double s=0; for(size_t i=0;i<nc;i++){w[i]=expf(A[i]-mxv);s+=w[i];} for(size_t i=0;i<nc;i++)w[i]/=s;
  fill(g.begin(),g.end(),0.f); for(size_t i=0;i<nc;i++){g[C[i]]=w[i];g[full^C[i]]=w[i];} up(g.data(),n,[](float&a,float&c){a+=c;}); double m1=0; for(size_t i=0;i<ne;i++){me[i]=g[E[i]];m1=max(m1,(double)me[i]);}
  if(it==1)first=1/m1; LB=max(LB,1/m1); if(getenv("V")&&it%20==0)printf("  %d cur %.3f UB %.3f\n",it,1/m1,UB); if(LB>stop)break;
  s=0; for(size_t i=0;i<ne;i++){x[i]=expf((float)e2*(me[i]-(float)m1));s+=x[i];} for(size_t i=0;i<ne;i++)x[i]/=s;
  fill(g.begin(),g.end(),0.f); for(size_t i=0;i<ne;i++)g[E[i]]=x[i]; up(g.data(),n,[](float&a,float&c){c+=a;}); double q=1e9; for(size_t i=0;i<nc;i++){mc[i]=g[C[i]]+g[full^C[i]];lw[i]=0.9f*lw[i]+mc[i]; smc[i]=0.95f*smc[i]+0.05f*mc[i]; A[i]-=(float)e1*(lw[i]);q=min(q,(double)smc[i]/(1-pow(0.95,it)));} if(q>0)UB=min(UB,1/q); if(UB<stop&&stop<1e5)break;
 }
 printf("LB %.4f UB %.4f it %d first %.4f ext %zu %.2fs %s\n",LB,UB,min(it,mx),first,nc,chrono::duration<double>(chrono::steady_clock::now()-t0).count(),LB>stop?"EXCLUDED":UB<stop?"open":"?"); fflush(stdout); } }
