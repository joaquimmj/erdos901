// aud H k mode seed N : independent brute force for SPEC section 4.  H: "v K" then K lines of 5 vertices.
// tab : exact integer tables (sums over e0,P,f,y1,y2) of every count used, from the definitions
// ex  : exact P(y1,y2 both forced | t1<=t2) summed over ALL configurations, per j, on a grid of (t1,t2)
// pt  : N random configurations: every intermediate inequality of kinds 1 and 2 checked exactly (inclusion-exclusion), random tangents
// sim : N random orders: counts per (j, fine cell a, fine cell b), V per cell, and the event (*)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <map>
#include <array>
using namespace std; typedef unsigned long long u64; typedef unsigned u32;
#define pc __builtin_popcount
int v,K,k; vector<u32> E; mt19937_64 rg; double U(){return (rg()>>11)*0x1p-53;}
struct Cfg{u32 e0,P,f;int y1,y2;};                    // y2=-1 when j=4 ; e0=0 when k=0
void lst(const Cfg&c,int y,vector<u32>&F,vector<int>&I,vector<u32>&full){   // edges forcing y: e&f={y}, e&e0 inside P ; F = other free vertices
  F.clear();I.clear();full.clear(); for(u32 e:E) if((e&c.f)==(1u<<y)&&!(e&c.e0&~c.P)){F.push_back(e&~c.e0&~(1u<<y));I.push_back(pc(e&c.e0));full.push_back(e);}}
template<class Fn> void all(Fn fn){ vector<u32> z=E; if(!k) z={0}; for(u32 e0:z){ vector<int> el; for(int x=0;x<v;x++) if(e0>>x&1) el.push_back(x);
  for(int s=0;s<(k?32:1);s++) if(pc(s)==k){ u32 P=0; for(int i=0;i<5;i++) if(s>>i&1) P|=1u<<el[i]; fn(e0,P);} } }
// signed polynomial of P(some S in A at t1 and some S' in B at t2) : coef[a][b] t1^a t2^b
struct Poly{ double c[33][33]; int ma,mb; };
void joint(const vector<u32>&A,const vector<u32>&B,u32 pre,Poly&p,bool inclA){ // inclA: A nonempty subset with sign (-1)^{|S|+1}; else "none of A" sign (-1)^{|S|}; pre realised at t1
  memset(p.c,0,sizeof p.c); p.ma=p.mb=0; int a=A.size(),b=B.size(); vector<u32> ub(1u<<b,0); for(u32 s=1;s<(1u<<b);s++) ub[s]=ub[s&(s-1)]|B[__builtin_ctz(s)];
  vector<u32> ua(1u<<a,0); for(u32 s=0;s<(1u<<a);s++){ if(s) ua[s]=ua[s&(s-1)]|A[__builtin_ctz(s)]; if(inclA&&!s) continue; u32 w=ua[s]|pre; int n=pc(w); double g=(pc(s)&1)^(inclA?1:0)?-1:1; if(n>p.ma)p.ma=n;
    for(u32 q=1;q<(1u<<b);q++){int m=pc(ub[q]&~w); if(m>p.mb)p.mb=m; p.c[n][m]+=(pc(q)&1)?g:-g;} } }
double ev(const Poly&p,double x,double y){ double r=0; for(int i=p.ma;i>=0;i--){double q=0; for(int j=p.mb;j>=0;j--) q=q*y+p.c[i][j]; r=r*x+q;} return r; }
double none(const vector<u32>&A,int n,u32 pre,double t){ double r=0; vector<u32> u(1u<<n,0); for(u32 s=0;s<(1u<<n);s++){ if(s)u[s]=u[s&(s-1)]|A[__builtin_ctz(s)]; r+=(pc(s)&1?-1:1)*pow(t,pc(u[s]|pre)); } return r; } // P(pre realised, first n not)
int main(int ac,char**av){ FILE*fh=fopen(av[1],"r"); if(fscanf(fh,"%d %d",&v,&K)!=2) return 1; for(int i=0;i<K;i++){u32 m=0;for(int j=0;j<5;j++){int x;if(fscanf(fh,"%d",&x)!=1)return 1;m|=1u<<x;}E.push_back(m);}
  k=atoi(av[2]); string mode=av[3]; rg.seed(atoi(av[4])); long N=ac>5?atol(av[5]):0; vector<u32>F1,F2,g1,g2; vector<int>I1,I2;
  if(mode=="tab"){ static long Cj[5],S1[5][5],S1b[5][5],S2[4][5][5][5],dA[5],dF[5],dd[5][5],npair[5]; 
    all([&](u32 e0,u32 P){ for(u32 f:E){ if(f==e0||(f&P)) continue; int j=pc(f&e0); Cj[j]++; for(int y1=0;y1<v;y1++) if((f&~e0)>>y1&1){ Cfg c{e0,P,f,y1,-1}; lst(c,y1,F1,I1,g1); for(int i:I1) S1[j][i]++;
          for(int y2=0;y2<v;y2++) if(y2!=y1&&((f&~e0)>>y2&1)){ npair[j]++; lst(c,y2,F2,I2,g2); for(int i:I2) S1b[j][i]++; for(size_t a=0;a<F1.size();a++)for(size_t b=0;b<F2.size();b++) S2[j][I1[a]][I2[b]][pc(F1[a]&F2[b])]++; } } }
      for(int x=0;x<v;x++) if(!(e0>>x&1)){ int n[5]={0},m[5]={0}; for(u32 e:E) if(e>>x&1){ int i=pc(e&e0); if(!(e&e0&~P)) n[i]++; if(!(e&P)) m[i]++; } for(int i=0;i<5;i++){dA[i]+=n[i];dF[i]+=m[i];for(int j=0;j<5;j++)dd[i][j]+=n[i]*m[j];} } });
    for(int j=0;j<5;j++){ printf("Cj %d %ld\nnp %d %ld\ndA %d %ld\ndF %d %ld\n",j,Cj[j],j,npair[j],j,dA[j],j,dF[j]); for(int i=0;i<5;i++){ printf("S1 %d %d %ld\nSb %d %d %ld\ndd %d %d %ld\n",j,i,S1[j][i],j,i,S1b[j][i],i,j,dd[i][j]); if(j<4)for(int b=0;b<5;b++)for(int z=0;z<5;z++) if(S2[j][i][b][z]) printf("S2 %d %d %d %d %ld\n",j,i,b,z,S2[j][i][b][z]); } } }
  if(mode=="ex"){ const int M=10; static double R[5][M+1][M+1]; long sk=0,nc=0; int big=0; Poly p; long part=N; // N = keep one configuration out of N (1 = all)
    all([&](u32 e0,u32 P){ for(u32 f:E){ if(f==e0||(f&P)) continue; int j=pc(f&e0); for(int y1=0;y1<v;y1++) if((f&~e0)>>y1&1) for(int y2=0;y2<v;y2++) if(y2!=y1&&((f&~e0)>>y2&1)){ if(part>1&&rg()%part) continue; Cfg c{e0,P,f,y1,y2}; lst(c,y1,F1,I1,g1); lst(c,y2,F2,I2,g2); nc++;
          int s=F1.size()+F2.size(); if(s>big)big=s; if(s>22){sk++;continue;} if(F1.empty()||F2.empty())continue; joint(F1,F2,0,p,true); for(int a=1;a<=M;a++)for(int b=a;b<=M;b++) R[j][a][b]+=ev(p,a/(double)M,b/(double)M); } } });
    fprintf(stderr,"k=%d configurations %ld, skipped %ld, largest |E1|+|E2| %d\n",k,nc,sk,big); for(int j=0;j<4;j++)for(int a=1;a<=M;a++)for(int b=a;b<=M;b++) printf("%d %d %d %.12g\n",j,a,b,R[j][a][b]); }
  if(mode=="pt"){ vector<Cfg> cs; vector<double> w; all([&](u32 e0,u32 P){ for(u32 f:E){ if(f==e0||(f&P)||pc(f&e0)>3) continue; for(int y1=0;y1<v;y1++) if((f&~e0)>>y1&1) for(int y2=0;y2<v;y2++) if(y2!=y1&&((f&~e0)>>y2&1)) cs.push_back({e0,P,f,y1,y2}); } });
    double mx[8]; for(double&x:mx)x=-1; long n=0,z4=0,sure=0,ends=0; const double tl[]={.05,.2,.4,.6,.8,.95,1.}; double mr=0;
    for(long it=0;it<N;it++){ Cfg c=cs[rg()%cs.size()]; lst(c,c.y1,F1,I1,g1); lst(c,c.y2,F2,I2,g2); if(F1.empty()||F2.empty()||F1.size()+F2.size()>16) continue; n++; Poly pj; joint(F1,F2,0,pj,true); size_t A=F1.size(),B=F2.size(); vector<Poly> pi(A);
      for(size_t a=0;a<A;a++) joint(vector<u32>(F1.begin(),F1.begin()+a),F2,F1[a],pi[a],false);
      for(size_t a=0;a<A;a++) for(size_t b=0;b<B;b++){ if((g1[a]>>c.y2&1)||(g2[b]>>c.y1&1)) mx[7]=1; int z=pc(F1[a]&F2[b]); if(z==4)z4++; if(4-I2[b]-z==0)sure++; if(z!=pc(g1[a]&g2[b]&~c.e0)||4-I2[b]-z!=pc(F2[b]&~F1[a])) mx[7]=2; }
      for(double t1:tl) for(double t2:tl) if(t1<=t2){ double ex=ev(pj,t1,t2),q=1,sI=0,sD=0,sG=0; for(size_t a=0;a<A;a++) q*=1-pow(t1,4-I1[a]); double Q=1-q; double L1=3*U(),L2=3*U(); if(U()<.2)L1=0; if(U()<.2)L2=0; double k1=exp(-L1)*(1-.1*U()*(U()<.5)),k2=exp(-L2)*(1-.1*U()*(U()<.5)),A1=1-k1*(1+L1),A2=1-k2*(1+L2); if(t2==1)ends++;
        double B1[5],b[5][5]; for(int i=0;i<5;i++){ double p=pow(t1,4-i); B1[i]=p>=1?1-A1:-k1*log1p(-p); for(int z=0;i+z<5;z++){ p=pow(t2,4-i-z); b[i][z]=p>=1?1-A2:-k2*log1p(-p);} } for(int i=0;i<5;i++)for(int z=1;i+z<5;z++) b[i][z]=max(b[i][z],b[i][0]);
        double lin1=A1,lin2=A2,ext=0; for(int i:I1) lin1+=B1[i]; for(int i:I2) lin2+=b[i][0];
        for(size_t a=0;a<A;a++){ double PI=none(F1,a,F1[a],t1),PD=ev(pi[a],t1,t2),qe=pow(t1,4-I1[a]),g=1,le=A2; for(size_t d=0;d<B;d++){int z=pc(F1[a]&F2[d]); g*=1-pow(t2,4-I2[d]-z); le+=b[I2[d]][z]; ext+=qe*(b[I2[d]][z]-b[I2[d]][0]);} double ge=1-g;
          mx[0]=max(mx[0],PI-qe); mx[1]=max(mx[1],PD-PI*ge); mx[2]=max(mx[2],ge-le); sI+=PI; sD+=PD; sG+=PI*ge; }
        mx[3]=max(mx[3],sI-Q); mx[4]=max(mx[4],fabs(sD-ex)); mx[5]=max(mx[5],max(Q-lin1,ex-Q)); mx[6]=max(mx[6],ex-(lin1*lin2+ext)); if(lin1*lin2+ext>0) mr=max(mr,ex/(lin1*lin2+ext)); } }
    printf("k=%d configs %ld (pairs with z=4: %ld, 4-i2-z=0: %ld, points with t2=1: %ld). Largest (left-right), must be <= rounding: P(I=e)-q_e %.1e | P(I=e,D)-P(I=e)g_e %.1e | g_e-tangent %.1e | sum P(I=e)-Q %.1e | decomposition gap %.1e | kind1 %.1e | kind2 %.1e ; membership flag %g ; largest exact/kind2 %.4f\n",k,n,z4,sure,ends,mx[0],mx[1],mx[2],mx[3],mx[4],mx[5],mx[6],mx[7],mr); }
  if(mode=="sim"){ const int G=10; static double C2[5][G][G],V[G],St[G],Ex[G]; static long nof=0,bad=0; vector<u64> one(K,0); for(int a=0;a<K;a++)for(int b=0;b<K;b++) if(pc(E[a]&E[b])==1) one[a]|=1ull<<b; vector<array<int,5>> vs(K); for(int a=0;a<K;a++){int q=0;for(int x=0;x<v;x++)if(E[a]>>x&1)vs[a][q++]=x;}
    double t[32]; u64 fo[32]; vector<int> ord(v); for(long r=0;r<N;r++){ for(int x=0;x<v;x++) t[x]=U(); u32 e0=0,P=0; if(k){ int a=rg()%K; e0=E[a]; auto q=vs[a]; for(int i=4;i>0;i--) swap(q[i],q[rg()%(i+1)]); for(int i=0;i<5;i++){ if(i<k){t[q[i]]=-U();P|=1u<<q[i];} else t[q[i]]=1+U(); } }
      memset(fo,0,sizeof fo); u32 lastm=0,firstm=0; int la[64]; for(int a=0;a<K;a++){ int l=vs[a][0],f=l; for(int i=1;i<5;i++){int x=vs[a][i]; if(t[x]>t[l])l=x; if(t[x]<t[f])f=x;} la[a]=l; fo[l]|=one[a]; lastm|=1u<<l; firstm|=1u<<f; }
      for(u32 m=lastm&firstm&~e0;m;m&=m-1){ V[(int)(t[__builtin_ctz(m)]*G)]++; }
      bool cell[G]={0}; for(int a=0;a<K;a++){ if(E[a]==e0||(E[a]&P)) continue; int j=pc(E[a]&e0); int y=-1,y2=-1; bool allf=true; for(int x:vs[a]){ if(y<0||t[x]<t[y]){y2=y;y=x;} else if(y2<0||t[x]<t[y2]) y2=x; if(!(fo[x]>>a&1)) allf=false; }
        if(!(fo[y]>>a&1)) continue; int c1=t[y]*G; if(j==4) C2[4][c1][0]++; else if(fo[y2]>>a&1) C2[j][c1][(int)(t[y2]*G)]++; if(allf) cell[c1]=true; }
      for(int c=0;c<G;c++) Ex[c]+=cell[c];
      // greedy colouring of the SPEC: red = last vertex of an edge whose other four are blue
      for(int x=0;x<v;x++)ord[x]=x; sort(ord.begin(),ord.end(),[&](int a,int b){return t[a]<t[b];}); u32 red=0; for(int x:ord) for(int a=0;a<K;a++) if(la[a]==x&&!(E[a]&red)){red|=1u<<x;break;}
      int f=-1; for(int a=0;a<K;a++){ if((E[a]&red)==E[a]){f=a;} if(!(E[a]&red)) bad++; } if(f<0){nof++;continue;} int y=-1; for(int x:vs[f]){ if(y<0||t[x]<t[y])y=x; if(!(fo[x]>>f&1)) bad++; } if((E[f]&P)||(k&&E[f]==e0)) bad++; if(t[y]<0||t[y]>=1) bad++; else St[(int)(t[y]*G)]++; }
    printf("N %ld nof %ld bad %ld\n",N,nof,bad); for(int c=0;c<G;c++) printf("V %d %.0f\nW %d %.0f\nX %d %.0f\n",c,V[c],c,St[c],c,Ex[c]); for(int j=0;j<5;j++)for(int a=0;a<G;a++)for(int b=0;b<G;b++) if(C2[j][a][b]) printf("F %d %d %d %.0f\n",j,a,b,C2[j][a][b]); }
}
