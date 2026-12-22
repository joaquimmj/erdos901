// exhaustive comparison of the filter in cover42.cpp's suspect() with a reference built from explicit vertices/edges
#define main cover_main
#include "../../exact42/check/cover42.cpp"
#undef main
#include <sstream>
#include <algorithm>
#include <random>
// reference: explicit vertices: free 0..h-1, a pool of 5 red (100..), 5 blue (200..)
struct Ref { int h,K,s,b,N; vector<vector<int>> E; vector<vector<int>> W; vector<int> rhs; vector<vector<char>> mono;
  Ref(int h,int K,int s,int b):h(h),K(K),s(s),b(b){
    int lost=(s*b)/6; if(lost*6<s*b) lost++; N=K-lost;
    for(int blue=0;blue<2;blue++) for(int U=0;U<(1<<h);U++){ vector<int> e; for(int t=0;t<h;t++) if((U>>t)&1) e.push_back(t); for(int i=0;(int)e.size()<5;i++) e.push_back((blue?200:100)+i); E.push_back(e);}
    int tot=1; for(int t=0;t<h;t++) tot*=3;
    for(int z=0;z<tot;z++){ int col[3],q=z,nr=s,nb=b; bool full=true; for(int t=0;t<h;t++){col[t]=q%3;q/=3; nr+=col[t]==1; nb+=col[t]==2; full&=col[t]!=0;}
      vector<int> w; vector<char> mo; for(auto&e:E){ int r=0,l=0; for(int x:e){ int c= x>=200?2:x>=100?1:col[x]; r+=c==1; l+=c==2;} w.push_back(6-r*l); mo.push_back(r==5||l==5);}
      W.push_back(w); rhs.push_back(6*K-nr*nb); if(full) mono.push_back(mo); } }
  int bits(const int*X) const { int r=0; int n=E.size(); int t=0; for(int c=0;c<n;c++) t+=X[c]; if(t>N) r|=1;
    for(auto&m:mono){ bool ok=false; for(int c=0;c<n;c++) ok|=X[c]&&m[c]; if(!ok) r|=2; }
    for(size_t i=0;i<W.size();i++){ int q=0; for(int c=0;c<n;c++) q+=W[i][c]*X[c]; if(q>rhs[i]) r|=4; } return r; } };
int main(int ac,char**av){ // K v h s nrandom(0=exhaustive)
  int K=atoi(av[1]),v=atoi(av[2]),hh=atoi(av[3]),ss=atoi(av[4]); long nr=atol(av[5]); int bb=v-hh-ss; Ref R(hh,K,ss,bb); int ex=ss==bb;
  { ostringstream o; o<<hh<<" "<<R.N<<" "<<ex<<" 0 1 "<<K<<" "<<ss<<" "<<bb<<"\n"; istringstream i(o.str()); cin.rdbuf(i.rdbuf()); static char sink[1000]; (void)sink;
    // fill globals: stop=true makes the enumeration return at once
    stop=true; FILE*f=freopen("/dev/null","w",stdout); (void)f; if(cover_main()) return 9; stop=false; }
  mons.clear(); Mon m; m.p=-1; m.q=-1; mons.push_back(m);
  Worker w; long n=0,acc=0,f1=0,f2=0,mis=0; int X[16]={0};
  auto test=[&]{ for(int i=0;i<nc;i++) w.x[i]=X[order_[i]]; nbad=0; w.suspect(); bool prod=nbad>0; int r=R.bits(X); n++; acc+=r==0; f1+=r==4; f2+=r==2; if(prod!=(r==0)) mis++; };
  if(!nr){ // all X, total<=N, no symmetry reduction
    function_:; struct Rec{ static void go(int i,int rem,int*X,decltype(test)&t){ if(i==nc){t();return;} for(int a=0;a<=rem;a++){X[i]=a;go(i+1,rem-a,X,t);} X[i]=0; } }; Rec::go(0,R.N,X,test);
  } else { mt19937 g(12345+v*100+ss); for(long i=0;i<nr;i++){ int act=1+g()%nc; vector<int> sup(nc); for(int c=0;c<nc;c++) sup[c]=c; shuffle(sup.begin(),sup.end(),g); for(int c=0;c<nc;c++) X[c]=0; int tot=g()%4?R.N-(int)(g()%min(4,R.N+1)):g()%(R.N+1); for(int k=0;k<tot;k++) X[sup[g()%act]]++; test(); } }
  fprintf(stderr,"K=%d v=%d h=%d s=%d b=%d N=%d: %ld X, admissible %ld, excl only by iii %ld, only by i %ld, MISMATCH %ld\n",K,v,hh,ss,bb,R.N,n,acc,f1,f2,mis); return mis!=0; }
