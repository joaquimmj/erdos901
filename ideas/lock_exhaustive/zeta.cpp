// Exact separation oracle.  Points 0..n-1.  g[mask] holds edge weights on input, subset sums after zeta().
// g++ -O3 -march=x86-64-v2 -shared -fPIC zeta.cpp -o zeta.so
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std; typedef uint32_t u;
extern "C" {
void zeta(float*g,int n){ for(int b=0;b<n;b++){ u h=1u<<b; for(u s=0;s<(1u<<n);s+=2*h) for(u t=s;t<s+h;t++) g[t+h]+=g[t]; } }
// bad[mask] bit k set iff some block of family k is inside mask
void orz(uint8_t*g,int n){ for(int b=0;b<n;b++){ u h=1u<<b; for(u s=0;s<(1u<<n);s+=2*h) for(u t=s;t<s+h;t++) g[t+h]|=g[t]; } }
// T has t<=3 roots; families: bit m-1 for the root set m (1..2^t-1). colouring S=red is extendable iff some colouring r of roots has
// no family m inside r with a red block, and none inside ~r with a blue block.  ok[bR | bB<<7]
static void table(int t,vector<uint8_t>&ok){ int M=(1<<t)-1; ok.assign(1<<14,0); for(int i=0;i<(1<<14);i++){ int R=i&127,B=i>>7; for(int r=0;r<=M&&!ok[i];r++){ bool good=true; for(int m=1;m<=M;m++){ if((m&~r)==0&&(R>>(m-1)&1))good=false; if((m&r)==0&&(B>>(m-1)&1))good=false; } if(good)ok[i]=1; } } }
// collects up to cap extendable colourings with g[S]+g[~S] < thr, best first; mn = min over all extendable; returns count, nx=# extendable (half)
int separate(const float*g,const uint8_t*bad,int n,int t,float thr,int cap,u*out,float*val,float*mn,double*nx){ vector<uint8_t> ok; table(t,ok); u full=(1u<<n)-1; vector<pair<float,u>> h; float m=1e9; double c=0;
 for(u s=0;s<(1u<<(n-1));s++){ u q=full^s; if(!ok[bad[s]|bad[q]<<7])continue; c++; float x=g[s]+g[q]; if(x<m)m=x; if(x<thr){ h.push_back({x,s}); push_heap(h.begin(),h.end()); if((int)h.size()>cap){pop_heap(h.begin(),h.end());h.pop_back();} } }
 sort(h.begin(),h.end()); for(size_t i=0;i<h.size();i++){out[i]=h[i].second;val[i]=h[i].first;} *mn=m;*nx=c; return h.size(); }
}
