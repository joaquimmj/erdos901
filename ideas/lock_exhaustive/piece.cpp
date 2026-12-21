// Pair piece of the decoupled union bound.  Lx, Ly = m1, m2 distinct 4-sets, C a 3-set, on n points, balanced colourings.
// M = (P(Ex)+P(Ey))/(t-1) + P(Exy and not Ex and not Ey), Ex: red and blue block in Lx; Exy: C mono of colour c, Lx and Ly have a block of colour -c.
// usage: piece n t m1 m2 secs seed     g++ -O3 -march=x86-64-v3 piece.cpp -o piece
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <random>
#include <chrono>
#include <cmath>
using namespace std; typedef uint32_t u; typedef uint64_t w64; mt19937 R; int n,t,m1,m2;
struct S{int W;vector<vector<w64>>P;S(int w):W(w),P(n,vector<w64>(w,0)){vector<int>I(n);for(int i=0;i<n;i++)I[i]=i;for(long s=0;s<64L*w;s++)for(int a=0;a<n/2;a++){swap(I[a],I[a+R()%(n-a)]);P[I[a]][s>>6]|=1ull<<(s&63);}}
 double f(const vector<u>&L,double*o=0){long a=0,b=0,c=0;for(int k=0;k<W;k++){w64 r[3]={0,0,0},l[3]={0,0,0};for(size_t i=0;i<L.size();i++){int g=(int)i<m1?0:(int)i<m1+m2?1:2;w64 x=~0ull,y=0;for(u m=L[i];m;m&=m-1){w64 p=P[__builtin_ctz(m)][k];x&=p;y|=p;}r[g]|=x;l[g]|=~y;}w64 ex=r[0]&l[0],ey=r[1]&l[1];a+=__builtin_popcountll(ex);b+=__builtin_popcountll(ey);c+=__builtin_popcountll(((r[2]&l[0]&l[1])|(l[2]&r[0]&r[1]))&~ex&~ey);}double q=64.*W;if(o){o[0]=a/q;o[1]=b/q;o[2]=c/q;}return (a+b)/q/(t-1)+c/q;}};
int main(int,char**av){n=atoi(av[1]);t=atoi(av[2]);m1=atoi(av[3]);m2=atoi(av[4]);double T=atof(av[5]);R.seed(atoi(av[6]));S sm(320);vector<u>L(m1+m2+1);for(size_t i=0;i<L.size();i++)while(__builtin_popcount(L[i])<(i+1==L.size()?3:4))L[i]|=1u<<(R()%n);
 double f=sm.f(L),best=0;vector<u>B=L;auto t0=chrono::steady_clock::now();double e;while((e=chrono::duration<double>(chrono::steady_clock::now()-t0).count()/T)<1){double tp=.004*(1-e)*(1-e)+1e-6;auto N=L;int rep=1+(R()%4==0);int i=R()%L.size();while(rep--){if(R()%6==0&&i<m1+m2){N[i]=L[R()%(m1+m2)];}u a,b;do a=1u<<(R()%n);while(!(N[i]&a));do b=1u<<(R()%n);while(N[i]&b);if(R()%8)N[i]^=a^b;if(rep)i=R()%L.size();}
  bool dup=false;for(size_t j=0;j<L.size();j++)for(size_t k=0;k<j;k++)if(N[j]==N[k]&&((int)j<m1||((int)k>=m1&&(int)j<m1+m2)))dup=true;if(dup)continue;double g=sm.f(N);if(g>=f||exp((g-f)/tp)*4294967296.>R()){L=N;f=g;}if(f>best){best=f;B=L;}}
 double o[3];double M=S(16384).f(B,o);printf("n %d t %d blocks %d %d M %.4f px %.4f py %.4f c %.4f  C(t,2)*M %.4f\n",n,t,m1,m2,M,o[0],o[1],o[2],t*(t-1)/2*M);}
