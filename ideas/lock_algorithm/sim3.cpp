// Random-default greedy RD(p): random order, each vertex has a default colour (red with prob p); it takes its default unless that
// completes an edge of the default colour, then the other colour.  Failure <=> a LOCK: a vertex w, last of two edges g, r with
// g-w of colour c, r-w of the other colour, w's default = colour of r... (w forced to c... completes g).  Prints P(fail), E#locks,
// and the union bounds  U0 = E sum_{(g,r,c)} 1[no wrong default]  ,  U1 = + 1[one wrong default y, y last of an edge meeting its side in y]
// U2 = + 1[>=2 wrong defaults] ; per pair (g,r) with g&r={w}, w last of both.
// usage: sim3 v K nH trials seed p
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
int main(int ac,char**av){ v=atoi(av[1]);K=atoi(av[2]);int nH=atoi(av[3]),tr=atoi(av[4]); rng.seed(atoi(av[5])); double p=atof(av[6]);
  int h=0; while(h<nH){ if(!cover())continue; h++;
    double fail=0,locks=0,u0=0,u1=0,u2=0,lw=0; vector<int> ord(v),pos(v),last(K); uniform_real_distribution<double> un(0,1);
    for(int q=0;q<tr;q++){ for(int i=0;i<v;i++)ord[i]=i; shuffle(ord.begin(),ord.end(),rng); for(int i=0;i<v;i++)pos[ord[i]]=i;
      U dred=0; for(int a=0;a<v;a++) if(un(rng)<p) dred|=1u<<a;
      for(int j=0;j<K;j++){int mx=-1; for(int a=0;a<v;a++)if((E[j]>>a&1)&&pos[a]>mx){mx=pos[a];last[j]=a;}}
      U red=0,blue=0; int nl=0; vector<char> lk(v,0);
      for(int i=0;i<v;i++){ int a=ord[i]; U x=1u<<a; bool cr=false,cb=false; for(U e:E) if(e&x){ if(((e&~x)&~red)==0)cr=true; if(((e&~x)&~blue)==0)cb=true; }
        bool dr=dred>>a&1; if(cr&&cb){nl++;lk[a]=1;} if(dr){ if(cr)blue|=x; else red|=x;} else { if(cb)red|=x; else blue|=x; } }
      bool f=false; for(U e:E) if((e&red)==e||(e&blue)==e)f=true; fail+=f; locks+=nl;
      for(int a=0;a<v;a++) lw+=lk[a];
      // union bound over ordered pairs (g,r), g&r={w}, w last of both; c = colour of g-w (R or B); w's default = colour of r-w... w default must be colour(r-side)?? :
      // lock at w: g-w colour c, r-w colour cbar.  w's final colour is c or cbar; if final colour = c then g mono; failing => one of them mono:
      // any lock fails. The default of w is free (either way w completes an edge of its colour). So no condition on w's default.
      for(int j=0;j<K;j++)for(int k=0;k<K;k++){ if(j==k)continue; int w=last[j]; if(last[k]!=w||(E[j]&E[k])!=(1u<<w))continue;
        // c = red for g=E[j] side: g-w default red, r=E[k]-w default blue (ordered pairs cover both colourings)
        U gs=E[j]&~(1u<<w), rs=E[k]&~(1u<<w); U wrong=(gs&~dred)|(rs&dred); int nw=__builtin_popcount(wrong);
        if(nw==0)u0++; else if(nw==1){ int y=__builtin_ctz(wrong); U side=(gs>>y&1)?E[j]:E[k]; bool ok=false; for(int m=0;m<K;m++) if(m!=j&&m!=k&&last[m]==y&&(E[m]&side)==(1u<<y))ok=true; u1+=ok; } else u2++; } }
    printf("H%d p %.2f  P(fail) %.4f  E#lock-vertices %.4f  union: U0 %.4f  U1 %.4f  U2(>=2 wrong, no forcing) %.4f   U0+U1 %.4f\n",h,p,fail/tr,lw/tr,u0/tr,u1/tr,u2/tr,(u0+u1)/tr); fflush(stdout); }
}
