// posall4.cpp: posall with pruning and optional linear constraints (number of rows, then nc weights and the right side) after the monomials
// posall.cpp in N threads : exact minimum of an integer polynomial of degree<=4 over all covering X in N^nc with total<=N  (nc=2*2^h, classes red masks then blue masks).
// The polynomial must be invariant under permutations of the free vertices and, if sym=1, under red<->blue.  Only representatives are visited: X_{1}>=X_{2}>=X_{4}.. (red singletons), and X_{red,0}>=X_{blue,0} if sym.
// input: h sym nmono, then lines  d i1..i4 coef   (indices padded by nc)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <array>
#include <thread>
#include <atomic>
#include <mutex>
#include <algorithm>
using namespace std; typedef long long L; typedef array<signed char,16> E;
int h,sym,nm,H,nc,N; vector<int> ord; struct S{int s,d,j;}; vector<S> st[17]; vector<int> sz; vector<char> cov; mutex mu; L gmin; int gx[16]; double gr; int rx[16]; const char*dump=0; vector<pair<double,array<unsigned char,16>>> allb; atomic<long> cnt{0},neg{0}; L gpt[64]; vector<vector<int>> dg; int ng=0; vector<array<int,17>> dom; 
bool prune=getenv("PRUNE")!=0; int PL=getenv("PL")?atoi(getenv("PL")):6;
struct W{ long np=0; vector<vector<L>> c; int x[16]; L mn; int bx[16]; double r; int brx[16]; long n,ng; L pt[64]; vector<pair<double,array<unsigned char,16>>> bad;
  void trim(size_t k){ if(bad.size()<=k)return; nth_element(bad.begin(),bad.begin()+k,bad.end()); bad.resize(k); }
  void leaf(L v,int tot,unsigned m){ n++; if(v<=0||v<mn){ if(!cov[m])return; for(auto&g:dom){ int z=0; for(int i=0;i<nc;i++)z+=g[i]*x[i]; if(z>g[16])return; } if(v<mn){mn=v;copy(x,x+nc,bx);} if(v<0){ng++; if(v<pt[tot])pt[tot]=v; double w=1+tot*tot/10.; double q=v/(w*w); if(dump){ array<unsigned char,16> b{}; for(int i=0;i<nc;i++)b[i]=x[i]; bad.push_back({q,b}); if(bad.size()>40000)trim(8000);} if(q<r){r=q;copy(x,x+nc,brx);}} } }
  void rec(int k,int tot,unsigned m){ int v=ord[k],hi=N-tot; if(sym&&v==H)hi=min(hi,x[0]); for(int t=1;t<h;t++)if(v==1<<t)hi=min(hi,x[1<<(t-1)]);
    if(k==nc-1){ const L*p=c[k].data(); for(int a=0;a<=hi;a++){ x[v]=a; L z=p[4]; z=z*a+p[3]; z=z*a+p[2]; z=z*a+p[1]; z=z*a+p[0]; leaf(z,tot+a,a?m|1u<<v:m);} x[v]=0; return; }
    const L*p=c[k].data(); L*q=c[k+1].data(); int Z=sz[k+1]; for(int a=0;a<=hi;a++){ x[v]=a; L pw[5]={1,a,(L)a*a,(L)a*a*a,(L)a*a*a*a}; fill(q,q+Z,0); for(auto&s:st[k])q[s.d]+=pw[s.j]*p[s.s]; if(prune&&nc-1-k<=PL){ const int*d=dg[k+1].data(); L lf=N-tot-a; L lw[5]={1,lf,lf*lf,lf*lf*lf,lf*lf*lf*lf}; __int128 b=0; for(int i=0;i<Z;i++)if(q[i]<0||d[i]==0)b+=(__int128)q[i]*lw[d[i]]; if(b>=0){np++;continue;} } rec(k+1,tot+a,a?m|1u<<v:m);} x[v]=0; } };
int main(int ac,char**av){ FILE*f=fopen(av[1],"r"); N=atoi(av[2]); int nt=atoi(av[3]); if(ac>4)dump=av[4]; if(fscanf(f,"%d %d %d",&h,&sym,&nm)!=3)return 2; H=1<<h; nc=2*H; ord={0,H}; for(int t=0;t<h;t++)ord.push_back(1<<t); for(int i=0;i<nc;i++)if(find(ord.begin(),ord.end(),i)==ord.end())ord.push_back(i);
  vector<int> pos(nc); for(int i=0;i<nc;i++)pos[ord[i]]=i; vector<map<E,int>> ix(nc+1); map<E,L> cur; __int128 bound=0;
  for(int i=0;i<nm;i++){ int d,a[4]; L c; if(fscanf(f,"%d %d %d %d %d %lld",&d,a,a+1,a+2,a+3,&c)!=6)return 2; E e{}; for(int j=0;j<4;j++)if(a[j]<nc)e[pos[a[j]]]++; cur[e]+=c; __int128 b=c<0?-(__int128)c:c; for(int j=0;j<d;j++)b*=N; bound+=b; }
  if(fscanf(f,"%d",&ng)==1)for(int i=0;i<ng;i++){ array<int,17> g{}; for(int j=0;j<nc;j++)if(fscanf(f,"%d",&g[j])!=1)return 2; if(fscanf(f,"%d",&g[16])!=1)return 2; dom.push_back(g); }
  if(bound>((__int128)1<<62)){printf("overflow risk\n");return 3;}
  // full monomial index per level: monomials in variables k..nc-1 of degree<=4; the last level is indexed by the exponent
  for(int k=0;k<=nc-1;k++){ E e{}; auto go=[&](auto&&self,int i,int left)->void{ if(i==nc){int n=ix[k].size(); ix[k][e]=n;return;} for(int a=0;a<=left;a++){e[i]=a;self(self,i+1,left-a);} e[i]=0; }; go(go,k,4); }
  { ix[nc-1].clear(); for(int a=0;a<=4;a++){E e{}; e[nc-1]=a; ix[nc-1][e]=a;} } sz.resize(nc); for(int k=0;k<nc;k++)sz[k]=ix[k].size(); dg.resize(nc); for(int k=0;k<nc;k++){dg[k].resize(sz[k]); for(auto&q:ix[k]){int d=0; for(int j=0;j<16;j++)d+=q.first[j]; dg[k][q.second]=d;}}
  for(int k=0;k<nc-1;k++)for(auto&q:ix[k]){E e=q.first; int j=e[k]; e[k]=0; st[k].push_back({q.second,ix[k+1].at(e),j});}
  cov.resize(1u<<nc); for(unsigned m=0;m<(1u<<nc);m++){ bool ok=true; for(int A=0;A<H&&ok;A++){ bool g=false; for(int U=0;U<H;U++) if((((U&~A)==0)&&(m>>U&1))||(((U&A)==0)&&(m>>(H+U)&1)))g=true; ok=g;} cov[m]=ok; }
  vector<L> c0(sz[0],0); for(auto&q:cur)c0[ix[0].at(q.first)]=q.second; gmin=(L)4e18; gr=0;
  // tasks: values of the first D variables
  int D=min(4,nc-2); vector<array<int,4>> task; { array<int,4> a{}; auto go=[&](auto&&self,int i,int tot)->void{ if(i==D){task.push_back(a);return;} int v=ord[i],hi=N-tot; if(sym&&v==H)hi=min(hi,a[0]); for(int t=1;t<h;t++)if(v==1<<t)hi=min(hi,a[pos[1<<(t-1)]]); for(int z=0;z<=hi;z++){a[i]=z;self(self,i+1,tot+z);} a[i]=0; }; go(go,0,0); }
  atomic<size_t> nx{0}; vector<thread> T; for(int t=0;t<nt;t++)T.emplace_back([&]{ W w; w.c.resize(nc); for(int k=0;k<nc;k++)w.c[k].resize(sz[k]); fill(w.x,w.x+16,0); w.mn=(L)4e18; w.r=0; w.n=w.ng=0; fill(w.pt,w.pt+64,(L)0); w.c[0]=c0; size_t i; while((i=nx++)<task.size()){ int tot=0; unsigned m=0; for(int k=0;k<D;k++){ int a=task[i][k],v=ord[k]; w.x[v]=a; tot+=a; if(a)m|=1u<<v; L pw[5]={1,a,(L)a*a,(L)a*a*a,(L)a*a*a*a}; fill(w.c[k+1].begin(),w.c[k+1].end(),0); for(auto&s:st[k])w.c[k+1][s.d]+=pw[s.j]*w.c[k][s.s]; } w.rec(D,tot,m); }
    lock_guard<mutex> g(mu); cnt+=w.n; allb.insert(allb.end(),w.bad.begin(),w.bad.end()); neg+=w.ng; for(int i=0;i<64;i++)gpt[i]=min(gpt[i],w.pt[i]); if(w.mn<gmin){gmin=w.mn;copy(w.bx,w.bx+nc,gx);} if(w.r<gr){gr=w.r;copy(w.brx,w.brx+nc,rx);} }); for(auto&t:T)t.join();
  if(dump){ sort(allb.begin(),allb.end()); if(allb.size()>20000)allb.resize(20000); FILE*o=fopen(dump,"wb"); for(auto&b:allb)fwrite(b.second.data(),1,nc,o); fclose(o); }
  printf("visited %ld negative_covers %ld min %lld at",cnt.load(),neg.load(),gmin); for(int i=0;i<nc;i++)printf(" %d",gx[i]); printf("\nworst_ratio %.17g at",gr); if(gr<0)for(int i=0;i<nc;i++)printf(" %d",rx[i]); printf("\nby_total"); for(int i=0;i<=N;i++)printf(" %lld",gpt[i]); printf("\n"); }
