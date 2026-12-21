// Moments of the greedy order conditioned on an edge e0 occupying exactly the positions P (roots at fixed positions, the other vertices random).
// Shared library used by cond.py.  Types: id m1 m2 m3 a b c d as in tab.cpp ; e1 = e0.  P contains the position of root r iff m0 has bit r.
#include <cstring>
#include <vector>
using namespace std;
static int n,v,N; static double Cb[64][64],F[64];
struct Ty{int id,m[3],a,b,c,d,reg[8]; double tot; bool d23;}; static vector<Ty> T;
static inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
static int pc(int m){return __builtin_popcount(m);}
static int NR;
extern "C" void cinit(int n_,int v_,int nr,int N_,int nt,const int*t){ n=n_;v=v_;N=N_;NR=nr;T.clear(); int W=v-nr; F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<64;j++)Cb[i][j]=j>i?0:(j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1);
  for(int k=0;k<nt;k++,t+=8){ Ty x; x.id=t[0]; for(int j=0;j<3;j++)x.m[j]=t[1+j]; x.a=t[4];x.b=t[5];x.c=t[6];x.d=t[7]; int*R=x.reg; R[0]=0;R[7]=x.a;R[6]=x.b;R[5]=x.c;R[3]=x.d; R[4]=n-pc(x.m[0])-x.a-x.b-x.c;R[2]=n-pc(x.m[1])-x.a-x.b-x.d;R[1]=n-pc(x.m[2])-x.a-x.c-x.d; double z=F[W]; int s=0; for(int q=1;q<8;q++){z/=F[R[q]];s+=R[q];} x.tot=z/F[W-s]; x.d23=x.m[1]==x.m[2]&&!R[6]&&!R[5]&&!R[2]&&!R[1]; T.push_back(x);} }
struct Kind{int seg,must,may;};
static double dist(const int*reg,const int*al,int r,int (*z)[3]){ // region r goes to P-zones z[1] if it contains e0 (bit 4), else z[0]
  while(r<8&&!reg[r])r++; if(r==8)return 1; int A=al[r]; if(!A)return 0; int k=reg[r]; int*c=z[r>>2&1]; int zs[3],nz=0; for(int j=0;j<3;j++)if(A>>j&1)zs[nz++]=j;
  double tot=0; if(nz==1){int j=zs[0]; if(c[j]<k)return 0; double w=C(c[j],k); c[j]-=k; tot=w*dist(reg,al,r+1,z); c[j]+=k; return tot;}
  if(nz==2){int j=zs[0],l=zs[1]; for(int u=0;u<=k;u++){ if(u>c[j]||k-u>c[l])continue; double w=C(c[j],u)*C(c[l],k-u); c[j]-=u;c[l]-=k-u; tot+=w*dist(reg,al,r+1,z); c[j]+=u;c[l]+=k-u;} return tot;}
  for(int u=0;u<=k;u++)for(int x=0;u+x<=k;x++){int y=k-u-x; if(u>c[0]||x>c[1]||y>c[2])continue; double w=C(c[0],u)*C(c[1],x)*C(c[2],y); c[0]-=u;c[1]-=x;c[2]-=y; tot+=w*dist(reg,al,r+1,z); c[0]+=u;c[1]+=x;c[2]+=y;} return tot; }
// segP[s], segN[s]: numbers of P / non-P positions in the open segments ; inP[s]: is special s in P ; sp: special positions
static double ways(const Kind*K,const Ty&t,int ns,const int*sp,const int*inP,const int*segP,const int*segN,int nr,const int*rp){
  int z[2][3]={{0,0,0},{0,0,0}}; for(int s=0;s<=ns;s++){z[0][s]=segN[s];z[1][s]=segP[s];} int rs[2]={-1,-1};
  for(int r=0;r<nr;r++){ int s=0,e=0; for(int j=0;j<3;j++)if(t.m[j]>>r&1)e|=4>>j; while(s<ns&&sp[s]<rp[r])s++; if(s<ns&&sp[s]==rp[r]){rs[r]=s; for(int j=1;j<3;j++){bool in=e&(4>>j); if(in&&!((K[j].must|K[j].may)>>s&1))return 0; if(!in&&(K[j].must>>s&1))return 0;}}
    else { if(--z[e>>2&1][s]<0)return 0; for(int j=1;j<3;j++)if((e&(4>>j))&&!(K[j].seg>>s&1))return 0; } }
  int al[8]; al[0]=0; int all=(1<<(ns+1))-1; for(int q=1;q<8;q++){al[q]=all; for(int j=1;j<3;j++)if(q&(4>>j))al[q]&=K[j].seg;}
  int R0[8]; memcpy(R0,t.reg,sizeof R0); double tot=0; int f[2],nf=0; for(int s=0;s<ns;s++)if(rs[0]!=s&&rs[1]!=s)f[nf++]=s;
  int mu[2]={0,0},ma[2]={0,0}; for(int k=0;k<nf;k++){int s=f[k]; mu[k]=inP[s]?4:0; for(int j=1;j<3;j++){if(K[j].must>>s&1)mu[k]|=4>>j; if(K[j].may>>s&1)ma[k]|=4>>j;}}
  for(int x=0;x<4;x++){ if(x&~ma[0])continue; if(nf<1&&x)continue; for(int y=0;y<4;y++){ if(y&~ma[1])continue; if(nf<2&&y)continue; int R[8]; memcpy(R,R0,sizeof R); int u[2]={nf>0?mu[0]|x:0,nf>1?mu[1]|y:0}; int zz[2][3]; memcpy(zz,z,sizeof zz); bool ok=true;
      for(int k=0;k<nf&&ok;k++){ if(u[k]){ if(--R[u[k]]<0)ok=false; } } if(ok)tot+=dist(R,al,1,zz); } }
  return tot; }
// out[i][ip][lt][5][N]: moments of a,b,ab,aa,bb at position i times x_{e0 at P} * C(W,n-|m0|) ; combos that no P realises stay 0
extern "C" void cpsi(const int*rp,int m0,double*out){ int nr=NR,W=v-nr; double nm=C(W,n-pc(m0)); Kind E={3,0,0},A={1,1,0},B={2,1,0}; Kind K[5][3]={{E,A,A},{E,B,B},{E,A,B},{E,A,A},{E,B,B}}; bool dup[5]={1,1,0,0,0};
  for(int i=0;i<v;i++){ int isr=-1,rb=0,rP=0; for(int r=0;r<nr;r++){if(rp[r]==i)isr=r; if(rp[r]<i){rb++; if(m0>>r&1)rP++;}} int rPa=0; for(int r=0;r<nr;r++)if(rp[r]>i&&(m0>>r&1))rPa++;
    for(int ip=0;ip<2;ip++){ if(isr>=0&&ip!=(m0>>isr&1))continue; for(int lt=0;lt<=n;lt++){ int gt=n-ip-lt; if(gt<0||lt<rP||gt<rPa||lt>i||gt>v-1-i)continue; int segP[3]={lt,gt,0},segN[3]={i-lt,v-1-i-gt,0}; if(segN[0]<rb-rP)continue;
      double*o=out+((size_t)((i*2+ip)*(n+1)+lt))*5*N; for(auto&t:T){ if(t.m[0]!=m0)continue; for(int e=0;e<5;e++){ if(dup[e]&&!t.d23)continue; double w=ways(K[e],t,1,&i,&ip,segP,segN,nr,rp); if(w)o[(size_t)e*N+t.id]+=w/t.tot*nm; } } } } } }
// for one P (bitmask): out[k][4][N], k over pairs i<q<=v-n+1 : sum over g (first i, second q) of 1, l, a, b  (l avoids i)
extern "C" void cphi(const int*rp,int m0,int P,double*out){ int nr=NR,W=v-nr; double nm=C(W,n-pc(m0)); Kind E={7,0,0},G={4,3,0},A={1,1,0},B={6,1,2},L={3,2,0}; Kind K[4][3]={{E,G,G},{E,G,L},{E,G,A},{E,G,B}}; size_t k=0;
  for(int i=0;i<v;i++)for(int q=i+1;q<=v-n+1;q++,k++){ int sp[2]={i,q},inP[2]={P>>i&1,P>>q&1},sP[3],sN[3]; int lo[3]={0,i+1,q+1},hi[3]={i,q,v}; for(int s=0;s<3;s++){sP[s]=0;for(int x=lo[s];x<hi[s];x++)sP[s]+=P>>x&1; sN[s]=hi[s]-lo[s]-sP[s];}
    for(auto&t:T){ if(t.m[0]!=m0)continue; for(int e=0;e<4;e++){ if(!e&&!t.d23)continue; double w=ways(K[e],t,2,sp,inP,sP,sN,nr,rp); if(w)out[(k*4+e)*N+t.id]+=w/t.tot*nm; } } } }
