// Row / moment-matrix evaluation of the four-edge tests (families of the public manuscript proof.md, own code).
// build: g++ -O3 -march=native -shared -fPIC four.cpp -o libfour.so
// An ordered pattern is g[0..15]: sizes of the regions of (E,F,G,H), bits 1,2,4,8.  wt = 1/(orbit size of its type).
#include <vector>
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <cmath>
using namespace std;
static double C[41][41], Fa[41]; static bool init_=false;
static void init(){ if(init_) return; for(int i=0;i<41;i++) for(int j=0;j<41;j++) C[i][j]= j==0?1:(i==0?0:C[i-1][j-1]+C[i-1][j]); Fa[0]=1; for(int i=1;i<41;i++) Fa[i]=Fa[i-1]*i; init_=true; }
static inline double cb(int n,int k){ return (k<0||n<0||k>n)?0:C[n][k]; }
static inline double fall(int a,int b){ if(b<0||a<0||b>a) return 0; double r=1; for(int i=0;i<b;i++) r*=a-i; return r; }
static double kern(int r,int d,int x,int y,int t){ if(!r) return 1; double s=0; for(int a=0;a<=r;a++) s+=((r-a)&1?-1:1)*cb(r,a)*fall(t,a)*fall(d-x-y+t,a)*fall(x-t,r-a)*fall(y-t,r-a); double q=fall(d,2*r); return q?s/q:0; }
static double KT[41][6][6][6][6]; static bool ki=false;
static void kinit(){ init(); if(ki) return; for(int d=0;d<41;d++)for(int r=0;r<6;r++)for(int x=0;x<6;x++)for(int y=0;y<6;y++)for(int t=0;t<6;t++) KT[d][r][x][y][t]=(t<=x&&t<=y&&x+y-t<=d)?kern(r,d,x,y,t):0; ki=true; }
extern "C" {
double kernel(int r,int d,int x,int y,int t){ kinit(); return KT[d][r][x][y][t]; }
// colourings with red counts b in the 8 cells c, hit by an edge with occupancy a (divided by the class size) : (K-3)N/W-1
void crow(const int*c,int na,const int*a,int nb,const int*b,double K,double*out){ init();
  for(int i=0;i<nb;i++){ const int*u=b+8*i; double W=1; for(int j=0;j<8;j++) W*=C[c[j]][u[j]];
    for(int k=0;k<na;k++){ const int*v=a+8*k; double p=1,q=1; for(int j=0;j<8;j++){ p*=cb(c[j]-v[j],u[j]); q*=cb(c[j]-v[j],c[j]-u[j]); } out[(size_t)i*na+k]=(K-3)*(p+q)/W-1; } } }
// squares rooted at a set S (|S|=s), possibly also at the edge E.
//  mode 0 (E,S): (zF^2 K(F,F)+(K-2) zF zG K(F,G)) * ((K-3) I_H + I_E+I_F+I_G - 1)          I = monochromatic for S     [local, v*, and e=0,5]
//  mode 1 (E,S): same with I = [S inside the edge], constant l                                                      [guest]
//  mode 2 (S)  : (zE^2 K(E,E)+(K-1) zE zF K(E,F)) * ((K-2) I_G + I_E+I_F - 1)                                        [old]
//  mode 3 (S)  : same with I = [S inside the edge], constant l
//  modes 4,5   : modes 2,3 with second factor (R-l)(R-l-1), R = number of edges with I=1 (E,F,G,H used)   [4: monochromatic, 5: contains S]
// block b: root occupancy be[b] (modes 0,1), kernel orders br[4b..], remap[b*216+occupancy code]=index or -1, size bn[b], out[b] = [types][N][N]
void rooted(int mode,int n,int s,double K,double l,int np,const signed char*pat,const int*typ,const double*wt,int nb,const int*be,const int*br,const int*remap,const int*bn,double**out){ kinit();
  double tot=C[n][s]; vector<pair<int64_t,double>> v; bool two=mode>=2;
  for(int p=0;p<np;p++){ const signed char*g=pat+16*p; int c[8],a[8],b[8]; for(int j=0;j<8;j++){ a[j]=g[j+8]; c[j]=g[j]+a[j]; } v.clear();
    int suf[9]; suf[8]=0; for(int j=7;j>=0;j--) suf[j]=suf[j+1]+c[j];
    int cnt[8]; // enumerate red counts
    auto leaf=[&](){ int e=b[1]+b[3]+b[5]+b[7], f=b[2]+b[3]+b[6]+b[7], gg=b[4]+b[5]+b[6]+b[7]; double W=1; for(int j=0;j<8;j++) W*=C[c[j]][b[j]];
      double val; auto I=[&](int x){ return (mode&1)? x==s : (x==0||x==5); };
      if(mode<=1){ double N; if(mode==0){ double q=1,r=1; for(int j=0;j<8;j++){ q*=cb(c[j]-a[j],b[j]); r*=cb(c[j]-a[j],c[j]-b[j]); } N=q+r; } else { N=1; for(int j=0;j<8;j++) N*=cb(a[j],b[j]); }
        val=(K-3)*N+W*(I(e)+I(f)+I(gg)-l); }
      else if(mode<=3) val=W*((K-2)*I(gg)+I(e)+I(f)-l);
      else { int e0=I(e)+I(f); double NH=0; // sets of the class hit by both G and H
        if(I(gg)){ if(mode==5){ NH=1; for(int j=0;j<8;j++) NH*=cb(a[j],b[j]); } else { double q=1,r=1; for(int j=0;j<8;j++){ q*=cb(c[j]-a[j],b[j]); r*=cb(c[j]-a[j],c[j]-b[j]); } NH=q+r; } }
        val=(K-2)*(K-3)*NH+W*((K-2)*2*(e0-l)*I(gg)+(e0-l)*(e0-l-1)); }
      if(val==0) return; int64_t key; if(!two) key=(((((((int64_t)e*6+b[3]+b[7])*6+c[3]+c[7]-b[3]-b[7])*6+b[2]+b[6])*6+b[5]+b[7])*6+c[5]+c[7]-b[5]-b[7])*6+b[4]+b[6])*6+b[7], key=key*6+b[6]; else key=((int64_t)e*6+f)*6+b[3]+b[7];
      v.push_back({key,val/tot}); };
    int j=0; // iterative odometer via recursion
    struct R{ static void go(int j,int left,const int*c,const int*suf,int*b,decltype(leaf)&L){ if(j==7){ b[7]=left; if(left<=c[7]) L(); return; } int lo=max(0,left-suf[j+1]),hi=min(c[j],left); for(int x=lo;x<=hi;x++){ b[j]=x; go(j+1,left-x,c,suf,b,L);} } };
    R::go(0,s,c,suf,b,leaf); (void)j;(void)cnt;
    sort(v.begin(),v.end(),[](auto&x,auto&y){return x.first<y.first;}); size_t m=0; for(size_t i=0;i<v.size();i++){ if(m&&v[m-1].first==v[i].first) v[m-1].second+=v[i].second; else v[m++]=v[i]; } v.resize(m);
    double w=wt[p]; int T=typ[p];
    for(auto&kv:v){ int64_t k=kv.first; double val=kv.second*w;
      if(!two){ int b6=k%6;k/=6; int b7=k%6;k/=6; int y2=k%6;k/=6; int y1=k%6;k/=6; int y0=k%6;k/=6; int x2=k%6;k/=6; int x1=k%6;k/=6; int x0=k%6;k/=6; int e=k;
        int D[4]={e,5-e,s-e,n-5-s+e}, X[4]={x0,x1,x2,5-x0-x1-x2}, Y[4]={y0,y1,y2,5-y0-y1-y2}, Z[4]={b7,c[7]-b7,b6,c[6]-b6}; int cx=(x0*6+x1)*6+x2, cy=(y0*6+y1)*6+y2;
        for(int q=0;q<nb;q++){ if(be[q]!=e) continue; int ix=remap[q*216+cx]; if(ix<0) continue; int N=bn[q]; const int*r=br+4*q; double kd=1,kc=1; int iy=remap[q*216+cy];
          for(int t=0;t<4;t++) if(r[t]) kd*=KT[D[t]][r[t]][X[t]][X[t]][X[t]]; double*O=out[q]+(size_t)T*N*N+ix*N; O[ix]+=val*kd;
          if(iy>=0){ for(int t=0;t<4;t++) if(r[t]) kc*=KT[D[t]][r[t]][X[t]][Y[t]][Z[t]]; O[iy]+=(K-2)*val*kc; } } }
      else { int t=k%6;k/=6; int f=k%6;k/=6; int e=k; int i=c[3]+c[7];
        for(int q=0;q<nb;q++){ int ix=remap[q*216+e]; if(ix<0) continue; int N=bn[q]; const int*r=br+4*q; double kd=1,kc=1; int iy=remap[q*216+f];
          if(r[0]) kd*=KT[s][r[0]][e][e][e], kc*=KT[s][r[0]][e][f][t]; if(r[1]) kd*=KT[n-s][r[1]][5-e][5-e][5-e], kc*=KT[n-s][r[1]][5-e][5-f][i-t];
          double*O=out[q]+(size_t)T*N*N+ix*N; O[ix]+=val*kd; if(iy>=0) O[iy]+=(K-1)*val*kc; } } } } }
// greedy orders: for a pair (E,F) with |E&F|=i, D=(neither,E,F,both).  masks: count vectors.  col[type] = column or -1
// endp[mask][col] : expected endpoint cost of a block with these counts ; step[q][mask][col] : pivot cost when the next free point is in cell q
void path(int n,double K,int i,int np,const signed char*pat,const int*typ,const double*wt,const int*col,int nc,int nm,const int*mk,double*endp,double*step,double*mass){ init();
  int D[4]={n-10+i,5-i,5-i,i}, E[4]={0,5-i,0,i}, F[4]={0,0,5-i,i};
  static double ff[41][12]; for(int a=0;a<41;a++) for(int b=0;b<12;b++) ff[a][b]=fall(a,b);
  for(int p=0;p<np;p++){ const signed char*g=pat+16*p; if(g[3]+g[7]+g[11]+g[15]!=i) continue; int c=col[typ[p]]; double w=wt[p]; mass[c]+=w; int G[4],H[4],Z[4]; for(int j=0;j<4;j++){ Z[j]=g[j+12]; G[j]=g[j+4]+Z[j]; H[j]=g[j+8]+Z[j]; }
    auto U=[&](const int*r,double f){ double den=1; for(int j=0;j<4;j++) den*=ff[D[j]][r[j]]; for(int m=0;m<nm;m++){ const int*b=mk+4*m; double x=f; for(int j=0;j<4&&x;j++) x*=ff[b[j]][r[j]]; if(x) endp[(size_t)m*nc+c]+=x/den; } };
    U(E,w);U(F,w);U(G,w*(K-2));
    auto P=[&](const int*A,const int*B,const int*T,double f,bool both){ if(T[0]+T[1]+T[2]+T[3]!=1) return; int q=T[0]?0:T[1]?1:T[2]?2:3; int u[4],v[4],e[4]; double den=1; for(int j=0;j<4;j++){ u[j]=A[j]-T[j]; v[j]=B[j]-T[j]; e[j]=D[j]-(j==q); den*=ff[D[j]][u[j]+v[j]+(j==q)]; } double*S=step+(size_t)q*nm*nc;
      for(int m=0;m<nm;m++){ const int*y=mk+4*m; if(y[q]>=D[q]) continue; double x=1,z=both; for(int j=0;j<4;j++){ x*=ff[y[j]][u[j]]*ff[e[j]-y[j]][v[j]]; if(both) z*=ff[y[j]][v[j]]*ff[e[j]-y[j]][u[j]]; } if(x+z) S[(size_t)m*nc+c]+=f*(x+z)/den; } };
    P(G,H,Z,w*(K-2)*(K-3),false); int t1[4]={0,G[1],0,G[3]},t2[4]={0,0,G[2],G[3]},t3[4]={0,0,0,i}; P(E,G,t1,w*(K-2),true); P(F,G,t2,w*(K-2),true); P(E,F,t3,w,true); } }
// panel: s red, h free (ordered), the rest blue, weights z indexed by (points in red, mask of free positions)
// midx[mask code] : index of a count vector, code = ((b0*S1+b1)*S2+b2)*S3+b3 with Sj=D[j]+1 ; zix[a*2^h+mask]= index of z or -1 ; out[nc][N][N] over the columns of class i
void panel(int n,int s,int h,double K,int i,int nc,int nm,const int*midx,const double*endp,const double*step,const double*mass,const int*zix,int N,double*out){ init();
  int D[4]={n-10+i,5-i,5-i,i}; auto code=[&](const int*b){ return midx[((b[0]*(D[1]+1)+b[1])*(D[2]+1)+b[2])*(D[3]+1)+b[3]]; };
  vector<vector<double>> st(h+1,vector<double>(nc)); int b[4]; double tot=C[n][s]; int H=1<<h;
  struct W{ int n,s,h,nc,nm,N,H; double K; const double*endp,*step,*mass; const int*zix; double*out; int*D; vector<vector<double>>&st; decltype(code)&cd;
    void go(int*b,int k,int me,int mf,int ae,int af,double pr){ if(k==h){ int r[4]; for(int j=0;j<4;j++) r[j]=D[j]-b[j]; const double*u=endp+(size_t)cd(r)*nc; int x=zix[ae*H+me],y=zix[af*H+mf]; double*v=st[k].data(); double*A=out;
          for(int c=0;c<nc;c++,A+=(size_t)N*N){ double t=pr*(v[c]+u[c]); A[x*N+x]+=t; A[x*N+y]+=(K-1)*t; } return; }
      for(int q=0;q<4;q++) if(b[q]<D[q]){ const double*u=step+((size_t)q*nm+cd(b))*nc; for(int c=0;c<nc;c++) st[k+1][c]=st[k][c]+u[c]; b[q]++; go(b,k+1,me|((q&1)<<k),mf|((q>>1)<<k),ae,af,pr*(D[q]-b[q]+1)/(n-s-k)); b[q]--; } } };
  W w{n,s,h,nc,nm,N,H,K,endp,step,mass,zix,out,D,st,code};
  for(b[1]=0;b[1]<=D[1];b[1]++)for(b[2]=0;b[2]<=D[2];b[2]++)for(b[3]=0;b[3]<=D[3];b[3]++){ b[0]=s-b[1]-b[2]-b[3]; if(b[0]<0||b[0]>D[0]) continue; double pr=C[D[0]][b[0]]*C[D[1]][b[1]]*C[D[2]][b[2]]*C[D[3]][b[3]]/tot; const double*u=endp+(size_t)code(b)*nc; for(int c=0;c<nc;c++) st[0][c]=u[c]-mass[c]; w.go(b,0,0,0,b[1]+b[3],b[2]+b[3],pr); } }
// integrality rows rooted at (E,F): class of sets S with counts b in (both,E,F,neither)... here cells ordered (neither,E,F,both)
// mode 0: R = number of monochromatic edges ; mode 1: number of edges containing S.  row k: (R-k)(R-k-1) averaged over the class
void introw(int mode,int n,double K,int i,int np,const signed char*pat,const int*typ,const double*wt,const int*col,int nc,int nb,const int*bb,const int*kk,double*out){ init();
  int D[4]={n-10+i,5-i,5-i,i};
  for(int p=0;p<np;p++){ const signed char*g=pat+16*p; if(g[3]+g[7]+g[11]+g[15]!=i) continue; int c=col[typ[p]]; double w=wt[p]; int G[4],H[4],Z[4]; for(int j=0;j<4;j++){ Z[j]=g[j+12]; G[j]=g[j+4]+Z[j]; H[j]=g[j+8]+Z[j]; } int z=Z[0]+Z[1]+Z[2]+Z[3];
    for(int r=0;r<nb;r++){ const int*b=bb+4*r; int s=b[0]+b[1]+b[2]+b[3], e=b[1]+b[3], f=b[2]+b[3]; double W=1,x=0,xx=0; for(int j=0;j<4;j++) W*=C[D[j]][b[j]]; int e0;
      if(mode==0){ e0=(e==0||e==5)+(f==0||f==5); double q=1,t=1,a=1,d=1,u=1,v=1; for(int j=0;j<4;j++){ int B=D[j]-b[j],un=G[j]+H[j]-Z[j]; q*=cb(D[j]-G[j],b[j]); t*=cb(D[j]-G[j],B); a*=cb(D[j]-un,b[j]); d*=cb(D[j]-un,B); if(!z){ u*=cb(D[j]-un,b[j]-G[j]); v*=cb(D[j]-un,b[j]-H[j]); } } x=q+t; xx=a+d+(z?0:u+v); }
      else { e0=(e==s)+(f==s); double q=1,a=1; for(int j=0;j<4;j++){ q*=cb(G[j],b[j]); a*=cb(Z[j],b[j]); } x=q; xx=a; }
      int k=kk[r]; out[(size_t)r*nc+c]+=w*((K-2)*(K-3)*xx/W+(K-2)*2*(e0-k)*x/W+(e0-k)*(e0-k-1)); } } }
}
