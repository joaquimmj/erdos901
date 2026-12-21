// Monte Carlo: how much do the successive refinements of "critical point" gain on pair-covering 5-uniform hypergraphs?
// usage: mc_loss v K samples seed [file with one edge list]   ; random near-regular pair-covering hypergraph found by local search
// counts, per uniform order: E#crit ; E#crit with second vertex ok ; ... with all 5 ok ; same with "red" condition ; P(greedy fails)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
using namespace std; typedef unsigned U;
int main(int c,char**a){ int v=atoi(a[1]),K=atoi(a[2]); long S=atol(a[3]); mt19937_64 g(atoi(a[4])); vector<U> E; const int n=5;
  if(c>5){ FILE*f=fopen(a[5],"r"); int x,k=0; U e=0; while(fscanf(f,"%d",&x)==1){ e|=1u<<x; if(++k==n){E.push_back(e);k=0;e=0;} } K=E.size(); }
  else { vector<vector<int>> cod(v,vector<int>(v,0)); vector<int> deg(v,0);
    auto cost=[&](){double z=0; for(int i=0;i<v;i++){z+=0.3*deg[i]*deg[i]; for(int j=0;j<i;j++)z+=cod[i][j]==0?6:cod[i][j]*cod[i][j]*0.5;} return z;};
    auto add=[&](U e,int s){for(int i=0;i<v;i++)if(e>>i&1){deg[i]+=s; for(int j=0;j<v;j++)if(j!=i&&(e>>j&1))cod[i][j]+=s;}};
    for(int k=0;k<K;k++){U e=0; while(__builtin_popcount(e)<n)e|=1u<<(g()%v); E.push_back(e); add(e,1);} double z=cost(),T=3; uniform_real_distribution<double> u(0,1);
    for(long it=0;it<400000;it++){ T=3*pow(0.05,it/4e5)*(1-it/4e5)+1e-3; int k=g()%K; U o=E[k],e=o; int x,y; do x=g()%v; while(!(e>>x&1)); do y=g()%v; while(e>>y&1); e^=1u<<x|1u<<y; if(find(E.begin(),E.end(),e)!=E.end())continue; add(o,-1);add(e,1); double w=cost(); if(w<=z||u(g)<exp((z-w)/T)){z=w;E[k]=e;}else{add(e,-1);add(o,1);} }
    int unc=0,mx=0,mn=99; for(int i=0;i<v;i++){mx=max(mx,deg[i]);mn=min(mn,deg[i]);for(int j=0;j<i;j++)unc+=!cod[i][j];} printf("v %d K %d uncovered pairs %d degrees %d..%d\n",v,K,unc,mn,mx); }
  if(getenv("DUMP")){FILE*f=fopen(getenv("DUMP"),"w"); for(U e:E){for(int i=0;i<v;i++)if(e>>i&1)fprintf(f,"%d ",i);fprintf(f,"\n");}fclose(f);}
  double n1=0,n2=0,n2w=0,n5=0,fail=0,any=0; vector<double> qs(6,0); vector<int> p(v),pos(v); for(int i=0;i<v;i++)p[i]=i;
  vector<vector<int>> V(K); for(int k=0;k<K;k++)for(int i=0;i<v;i++)if(E[k]>>i&1)V[k].push_back(i);
  vector<int> srt(K*n); vector<U> lastm(v);
  for(long s=0;s<S;s++){ shuffle(p.begin(),p.end(),g); for(int i=0;i<v;i++)pos[p[i]]=i; vector<vector<int>> L(v),Fi(v);
    for(int k=0;k<K;k++){ int*q=&srt[k*n]; for(int j=0;j<n;j++)q[j]=pos[V[k][j]]; sort(q,q+n); L[q[4]].push_back(k); Fi[q[0]].push_back(k); }
    // greedy
    U blue=0; for(int i=0;i<v;i++){ for(int k:L[i]){ bool r=true; for(int j=0;j<4;j++)if(blue>>srt[k*n+j]&1)r=false; if(r){blue|=1u<<i;break;} } }
    bool f=false; for(int k=0;k<K;k++){ bool b=true; for(int j=0;j<n;j++)if(!(blue>>srt[k*n+j]&1))b=false; f|=b; } fail+=f; int cr=0;
    for(int i=0;i<v;i++) if(L[i].size()&&Fi[i].size()){ cr++; n1++; int best=0; bool w2=false; for(int k:Fi[i]){ int j=1; for(;j<n;j++){ int q=srt[k*n+j]; bool ok=false; for(int e:L[q]) if(__builtin_popcount(E[e]&E[k])==1)ok=true; if(!ok)break; } best=max(best,j); if(L[srt[k*n+1]].size())w2=true; } n2w+=w2; for(int j=1;j<=best;j++)qs[j]++; }
    any+=cr>0; }
  printf("E#crit %.4f | second vertex last of an edge %.4f, of an edge meeting g only there %.4f, third %.4f, fourth %.4f, fifth %.4f | P(some crit) %.4f | P(greedy fails) %.4f\n",n1/S,n2w/S,qs[2]/S,qs[3]/S,qs[4]/S,qs[5]/S,any/S,fail/S);
}
