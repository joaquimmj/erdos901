// Symmetry-reduced Gram tensors on quadruples of distinct edges (level four), all isotypic components.
// usage: gram4 n v m L out fams [sl] ; m may be fractional; fams = letters among P L O Q G J B H ; sl = extra cut sizes (0: only v/2)
// Output: out.txt (types and block index lists), out.bin (doubles, block by block: [type][a<=b]).
// Entry [t][a,b] = sum over the 24 orders of the type t of the coefficient of z_a z_b, monomials on k<4 edges being lifted by
// 1/((m-k)...(m-3)).  Families (phi = sum over edges J of z(occupancy of J) times a product of r_c membership differences in cell c):
//  P i r0..r3 : sum over ordered (E,F), |E&F|=i ; cells both, E, F, none ; J not in {E,F}
//  L s e r..  : x_E (R(S)-1) phi^2 ; cells ES, E-S, S-E, rest ; J != E           O s r r : (R(S)-1) phi^2 ; cells S, rest
//  Q s k r r  : (R(S)-k)(R(S)-k-1) phi^2                                        G t e r.. : x_E (d(T)-l) phi^2, |T|=t
//  J t k r r  : (d(T)-k)(d(T)-k-1) phi^2 ;  I t k r r : (d(T)-k) phi^2          B s  : (sum over pairs {F,G} of psi)^2, S-invariant
//  H s h r r  : greedy panel (orders: s red, h free, s' blue) B(pi) phi^2       and out.path: greedy step/endpoint tensors
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
#include <functional>
using namespace std; typedef array<int,16> Ty; typedef array<int,4> V4; typedef vector<int> VI;
int n,v,Lm; double m,l2,l3,l1; double Cb[64][64],Fa[64];
double C(int a,int b){return (b<0||a<0||b>a)?0:Cb[a][b];} double fall(int a,int b){return b<0?0:C(a,b)*Fa[b];}
#define PC __builtin_popcount
double Kr(int r,int d,int x,int y,int t){ if(!r)return 1; double s=0; for(int a=0;a<=r;a++)s+=((r-a)&1?-1:1)*C(r,a)*fall(t,a)*fall(d-x-y+t,a)*fall(x-t,r-a)*fall(y-t,r-a); return s/fall(d,2*r); }
static double KT[7][64][7][7][7];
vector<Ty> ty; map<Ty,int> id;
Ty can(const Ty&g){ int p[4]={0,1,2,3}; Ty b=g; do{Ty u; u[0]=g[0]; for(int q=1;q<16;q++){int z=0; for(int i=0;i<4;i++)if(q>>i&1)z|=1<<p[i]; u[z]=g[q];} bool gt=false; for(int q=1;q<16;q++)if(u[q]!=b[q]){gt=u[q]>b[q];break;} if(gt)b=u;}while(next_permutation(p,p+4)); return b;}
void types(){ vector<VI> cur={{v}}; for(int e=0;e<4;e++){ vector<VI> nx; int R=1<<e; for(auto&t:cur){ VI x(R,0); function<void(int,int)> rec=[&](int q,int left){ if(q==R){ if(left)return; for(int f=0;f<e;f++){bool eq=true; for(int z=0;z<R;z++)if(x[z]!=((z>>f&1)?t[z]:0))eq=false; if(eq)return;} VI u(2*R); for(int z=0;z<R;z++){u[z]=t[z]-x[z];u[z|R]=x[z];} nx.push_back(u); return;} for(int k=0;k<=min(left,t[q]);k++){x[q]=k;rec(q+1,left-k);} x[q]=0; }; rec(0,n);} cur=nx; }
  for(auto&t:cur){Ty g; for(int q=0;q<16;q++)g[q]=t[q]; Ty c=can(g); if(!id.count(c)){id[c]=0;} } for(auto&x:id){x.second=ty.size();ty.push_back(x.first);} }
struct Blk{ string key; int nc; V4 D,r; vector<V4> ix; map<V4,int> at; int N; long off; short lut[2401]; };
int enc(const V4&x){return x[0]+7*(x[1]+7*(x[2]+7*x[3]));}
vector<Blk> B;
int addBlk(const string&key,int nc,V4 D,V4 r,vector<V4> skip){ Blk b; b.key=key;b.nc=nc;b.D=D;b.r=r; for(int c=0;c<nc;c++)if(D[c]<2*r[c])return -1; memset(b.lut,-1,sizeof b.lut);
  V4 x; for(x[0]=0;x[0]<=min(n,D[0]);x[0]++)for(x[1]=0;x[1]<=min(n,D[1]);x[1]++)for(x[2]=0;x[2]<=min(n,D[2]);x[2]++){x[3]=n-x[0]-x[1]-x[2]; if(x[3]<0||x[3]>D[3])continue; bool ok=true; for(int c=0;c<4;c++)if(min(x[c],D[c]-x[c])<r[c])ok=false; for(auto&s:skip)if(s==x)ok=false; if(!ok)continue; b.lut[enc(x)]=b.ix.size(); b.ix.push_back(x);} 
  b.N=b.ix.size(); if(!b.N)return -1; B.push_back(b); return B.size()-1; }
vector<V4> rvec(const V4&D){ vector<V4> o; V4 r; for(r[0]=0;2*r[0]<=D[0];r[0]++)for(r[1]=0;2*r[1]<=D[1];r[1]++)for(r[2]=0;2*r[2]<=D[2];r[2]++)for(r[3]=0;2*r[3]<=D[3];r[3]++)if(r[0]+r[1]+r[2]+r[3]<=n)o.push_back(r); return o; }
string S(const char*f,initializer_list<int> a){string s=f; for(int x:a)s+=" "+to_string(x); return s;}
struct Fam{ vector<int> b; }; // block ids sharing the same cells and index source
map<int,Fam> FP,FL,FG,FO,FQ,FJ,FI; map<int,Fam> FH; map<int,int> FB; vector<map<V4,int>> BI(64);
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);m=atof(av[3]);Lm=atoi(av[4]);string o=av[5],f=av[6]; int sl=ac>7?atoi(av[7]):0; int rmax=ac>8?atoi(av[8]):n; int hmax=ac>9?atoi(av[9]):4; auto on=[&](char c){return f.find(c)!=string::npos;};
  l3=1/(m-3);l2=l3/(m-2);l1=l2/(m-1); Fa[0]=1; for(int i=1;i<64;i++)Fa[i]=Fa[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  for(int r=0;r<=n;r++)for(int d=2*r;d<=v;d++)for(int x=0;x<=min(n,d);x++)for(int y=0;y<=min(n,d);y++)for(int t=max(0,x+y-d);t<=min(x,y);t++)KT[r][d][x][y][t]=Kr(r,d,x,y,t);
  types(); int T=ty.size(); auto rs=[&](const V4&D){auto R=rvec(D); vector<V4> o; for(auto&r:R)if(r[0]+r[1]+r[2]+r[3]<=rmax)o.push_back(r); return o;};
  if(on('P'))for(int i=max(0,2*n-v);i<n;i++){V4 D={i,n-i,n-i,v-2*n+i}; for(auto&r:rs(D)){int k=addBlk(S("P",{i,r[0],r[1],r[2],r[3]}),4,D,r,{{i,n-i,0,0},{i,0,n-i,0}}); if(k>=0)FP[i].b.push_back(k);}}
  vector<int> cuts; for(int s=v/2;s>=max(1,v/2-sl);s--)cuts.push_back(s);
  for(int s:cuts){ if(on('L'))for(int e=max(1,s-(v-n));e<min(n,s+1);e++){ if(2*s==v&&2*e>n)continue; V4 D={e,n-e,s-e,v-n-s+e}; for(auto&r:rs(D)){int k=addBlk(S("L",{s,e,r[0],r[1],r[2],r[3]}),4,D,r,{{e,n-e,0,0}}); if(k>=0)FL[s*100+e].b.push_back(k);}}
    V4 D={s,0,0,v-s}; for(int a=0;a<=n;a++)for(int b=0;a+b<=min(n,rmax);b++){ if(2*a>s||2*b>v-s)continue; V4 r={a,0,0,b}; if(on('O')){int k=addBlk(S("O",{s,a,b}),4,D,r,{}); if(k>=0)FO[s].b.push_back(k);} if(on('Q'))for(int q=1;q<=3;q++){int k=addBlk(S("Q",{s,q,a,b}),4,D,r,{}); if(k>=0)FQ[s*10+q].b.push_back(k);} }
    if(on('B')){ Blk b; b.key=S("B",{s}); b.nc=0;b.D=b.r={0,0,0,0}; for(int x=0;x<=n;x++)for(int y=x;y<=n;y++)for(int p=0;p<=x;p++)for(int q=0;q<=n-y;q++){ if(p+q>=n||x+y-p>s||2*n-x-y-q>v-s)continue; V4 z={x,y,p,q}; b.at[z]=b.ix.size(); b.ix.push_back(z);} b.N=b.ix.size(); B.push_back(b); FB[s]=B.size()-1; BI[s]=b.at; } }
  auto ell=[&](int t){return t==1?Lm:1;};
  if(on('G'))for(int t=1;t<=2;t++)for(int e=0;e<=t;e++){ V4 D={e,n-e,t-e,v-n-t+e}; for(auto&r:rs(D)){int k=addBlk(S("G",{t,e,r[0],r[1],r[2],r[3]}),4,D,r,{{e,n-e,0,0}}); if(k>=0)FG[t*100+e].b.push_back(k);}}
  for(int t=1;t<=2;t++){ V4 D={t,0,0,v-t}; for(int a=0;2*a<=t;a++)for(int b=0;a+b<=min(n,rmax);b++){ V4 r={a,0,0,b}; if(on('I')){int k=addBlk(S("I",{t,ell(t),a,b}),4,D,r,{}); if(k>=0)FI[t].b.push_back(k);} if(on('J'))for(int q=ell(t);q<ell(t)+(t==1?5:3);q++){int k=addBlk(S("J",{t,q,a,b}),4,D,r,{}); if(k>=0)FJ[t*100+q].b.push_back(k);} } }
  // panels: index (a = points in the red block, mask of free slots) ; stored as V4 {a,mask,0,0}
  vector<int> PH; if(on('H'))for(int h=1;h<=hmax;h++){ int s=(v-h)/2,s2=v-h-s; for(int a=0;a<=min(n,2);a++)for(int b=0;b<=min(n,2);b++){ if(a+b>rmax||2*a>s||2*b>s2)continue; Blk K; K.key=S("H",{s,h,a,b}); K.nc=2; K.D={s,s2,h,0}; K.r={a,b,0,0}; for(int x=0;x<=n;x++)for(int q=0;q<(1<<h);q++){int y=n-x-PC(q); if(y<0||x>s||y>s2||min(x,s-x)<a||min(y,s2-y)<b)continue; V4 z={x,q,0,0}; K.at[z]=K.ix.size(); K.ix.push_back(z);} K.N=K.ix.size(); if(!K.N)continue; B.push_back(K); FH[h].b.push_back(B.size()-1);} }
  long off=0; for(auto&b:B){b.off=off; off+=(long)T*b.N*(b.N+1)/2;} vector<double> A(off,0.);
  // greedy nodes
  int nodeo[8],nn=0; V4 ND[8]; for(int i=0;i<n;i++){nodeo[i]=nn; ND[i]={v-2*n+i,n-i,n-i,i}; if(v-2*n+i<0){ND[i]={0,0,0,0};continue;} nn+=(ND[i][0]+1)*(ND[i][1]+1)*(ND[i][2]+1)*(ND[i][3]+1);} // kinds: 0 endpoint, 1..4 step into cell
  auto node=[&](int i,const V4&b){auto&D=ND[i]; return nodeo[i]+b[0]+(D[0]+1)*(b[1]+(D[1]+1)*(b[2]+(D[2]+1)*b[3]));};
  bool pt=on('H')||on('p'); vector<double> PT(pt?(long)T*nn*5:0,0.),MS(T*n,0.);
  #pragma omp parallel for schedule(dynamic,2)
  for(int t=0;t<T;t++){ const Ty&g=ty[t]; auto put=[&](Blk&b,int x,int y,double w){ if(x<0||y<0||x>y)return; A[b.off+(long)t*b.N*(b.N+1)/2+x*b.N-x*(x-1)/2+(y-x)]+=w; };
    auto cnt=[&](const Ty&c,int must){int s=0; for(int q=0;q<16;q++)if((q&must)==must)s+=c[q]; return s;}; int I1[16]; for(int q=0;q<16;q++)I1[q]=cnt(g,q);
    // -------- P
    if(on('P')||pt)for(int E=0;E<4;E++)for(int F=0;F<4;F++)if(F!=E){ int i=I1[1<<E|1<<F]; int G=0; while(G==E||G==F)G++; int H=6-E-F-G; int e=1<<E,ff=1<<F; MS[t*n+i]+=2;
      auto oc=[&](int M)->V4{int a=I1[e|ff|M],b=I1[e|M]-a,c=I1[ff|M]-a; return V4{a,b,c,I1[M]-a-b-c};}; V4 xg=oc(1<<G),xh=oc(1<<H),xt=oc(1<<G|1<<H);
      if(on('P'))for(int k:FP[i].b){Blk&b=B[k]; int a=b.lut[enc(xg)],c=b.lut[enc(xh)]; if(a<0&&c<0)continue; double kg=1,kh=1,kc=1; for(int z=0;z<4;z++){int r=b.r[z],d=b.D[z]; if(!r)continue; if(a>=0)kg*=KT[r][d][xg[z]][xg[z]][xg[z]]; if(c>=0)kh*=KT[r][d][xh[z]][xh[z]][xh[z]]; if(a>=0&&c>=0)kc*=KT[r][d][xg[z]][xh[z]][xt[z]];}
        put(b,a,a,kg*l3); put(b,c,c,kh*l3); if(a>=0&&c>=0){put(b,a,c,kc);put(b,c,a,kc);} }
      if(pt){ // greedy tensors, cells none,E,F,both
        auto rv=[](const V4&a){return V4{a[3],a[1],a[2],a[0]};}; V4 X[4]; X[0]=V4{0,n-i,0,i};X[1]=V4{0,0,n-i,i};X[2]=rv(xg);X[3]=rv(xh); V4 D=ND[i]; int R[4]={e,ff,1<<G,1<<H};
        struct Pv{int q;V4 u,w;double c;}; vector<Pv> pv; auto pair=[&](int a,int b,double c){ int z=R[a]|R[b]; if(I1[z]!=1)return; int q=I1[z|e|ff]?3:I1[z|e]?1:I1[z|ff]?2:0; V4 u=X[a],w=X[b]; u[q]--;w[q]--; pv.push_back({q,u,w,c}); };
        pair(0,1,2*l2);pair(1,0,2*l2); for(int a=2;a<4;a++)for(int c=0;c<2;c++){pair(c,a,l3);pair(a,c,l3);} pair(2,3,1);pair(3,2,1);
        double cu[4]={2*l2,2*l2,l3,l3}; V4 b; for(b[3]=0;b[3]<=D[3];b[3]++)for(b[2]=0;b[2]<=D[2];b[2]++)for(b[1]=0;b[1]<=D[1];b[1]++)for(b[0]=0;b[0]<=D[0];b[0]++){ double*Q=&PT[((long)t*nn+node(i,b))*5]; for(int a=0;a<4;a++){double p=cu[a]; for(int z=0;z<4&&p;z++)if(X[a][z])p*=fall(b[z],X[a][z])/fall(D[z],X[a][z]); Q[0]+=p;}
          for(auto&y:pv){ if(b[y.q]>=D[y.q])continue; double p=y.c; for(int z=0;z<4&&p;z++){int dl=z==y.q; p*=fall(b[z],y.u[z])*fall(D[z]-dl-b[z],y.w[z])/fall(D[z],y.u[z]+y.w[z]+dl);} Q[1+y.q]+=p; } } } }
    // -------- cuts / small sets
    Ty b; b.fill(0); auto leaf=[&](int s,double w,int mode){ int f4[4],p2[16],p3[16]; for(int q=0;q<16;q++)p2[q]=0; for(int q=1;q<16;q++)if(b[q])for(int z=q;z;z=(z-1)&q)p2[z]+=b[q]; (void)p3; for(int a=0;a<4;a++)f4[a]=p2[1<<a];
      double y[4]; for(int a=0;a<4;a++)y[a]=mode==0?(f4[a]==0||f4[a]==n):(f4[a]==s);
      double l=mode==0?1:ell(s);
      // rooted at E
      map<int,Fam>&FR=mode?FG:FL; if(mode?on('G'):on('L'))for(int E=0;E<4;E++){ int e=f4[E],eb=1<<E; auto it=FR.find(s*100+e); if(it==FR.end())continue; double yE=mode?y[E]:0; int J[3],c=0; for(int a=0;a<4;a++)if(a!=E)J[c++]=a;
        V4 X[3],O[3]; auto oc=[&](int M)->V4{int a=p2[eb|M],z=I1[eb|M]-a,u=p2[M]-a; return V4{a,z,u,I1[M]-a-z-u};}; for(int a=0;a<3;a++){X[a]=oc(1<<J[a]); O[a]=oc((1<<J[(a+1)%3])|(1<<J[(a+2)%3]));}
        double cd[3],cc[3]; for(int a=0;a<3;a++){double A1=y[J[a]],B1=y[J[(a+1)%3]],C1=y[J[(a+2)%3]]; cd[a]=w*(2*(yE+A1-l)*l2+(B1+C1)*l3); cc[a]=w*((yE+B1+C1-l)*l3+A1);} // cc[a]: pair opposite to a
        for(int k:it->second.b){Blk&q=B[k]; int ix[3]; for(int a=0;a<3;a++)ix[a]=q.lut[enc(X[a])]; 
          for(int a=0;a<3;a++){ if(ix[a]>=0&&cd[a]){double kk=1; for(int z=0;z<4;z++)if(q.r[z])kk*=KT[q.r[z]][q.D[z]][X[a][z]][X[a][z]][X[a][z]]; put(q,ix[a],ix[a],kk*cd[a]);}
            int p=(a+1)%3,u=(a+2)%3; if(ix[p]>=0&&ix[u]>=0&&cc[a]){double kk=1; for(int z=0;z<4;z++)if(q.r[z])kk*=KT[q.r[z]][q.D[z]][X[p][z]][X[u][z]][O[a][z]]; if(kk){put(q,ix[p],ix[u],kk*cc[a]);put(q,ix[u],ix[p],kk*cc[a]);} } } } }
      // unrooted, linear or quadratic multiplier
      auto un=[&](vector<int>&bl,double c0,double c1,double c2){ // multiplier c0+c1 Y+c2 Y^2, Y=sum y
        double cd[4],cc[4][4]; double tot=y[0]+y[1]+y[2]+y[3]; for(int a=0;a<4;a++){ double o1=tot-y[a],o2=o1*o1; for(int z=0;z<4;z++)if(z!=a)o2-=y[z]*y[z]; double A1=y[a]; // o2: ordered pairs of distinct others
            cd[a]=w*(6*l1*(c0+c1*A1+c2*A1*A1)+2*l2*(c1+2*c2*A1+c2)*o1+l3*c2*o2);
            for(int z=0;z<4;z++)if(z!=a){double A2=y[a]+y[z],r=tot-A2,rp=r*r; for(int u=0;u<4;u++)if(u!=a&&u!=z)rp-=y[u]*y[u]; cc[a][z]=w*(2*l2*(c0+c1*A2+c2*A2*A2)+l3*(c1+2*c2*A2+c2)*r+c2*rp);} }
        for(int k:bl){Blk&q=B[k]; int r1=q.r[0],r2=q.r[3],d1=q.D[0],d2=q.D[3]; int ix[4]; for(int a=0;a<4;a++)ix[a]=q.lut[enc(V4{f4[a],0,0,n-f4[a]})]; for(int a=0;a<4;a++)if(ix[a]>=0)for(int z=0;z<4;z++)if(ix[z]>=ix[a]){ int M=1<<a|1<<z; double kk=KT[r1][d1][f4[a]][f4[z]][p2[M]]*KT[r2][d2][n-f4[a]][n-f4[z]][I1[M]-p2[M]]; put(q,ix[a],ix[z],kk*(a==z?cd[a]:cc[a][z])); } } };
      if(mode==0){ if(on('O'))un(FO[s].b,-1,1,0); if(on('Q'))for(int k=1;k<=3;k++)un(FQ[s*10+k].b,k*(k+1.),-(2*k+1.),1);
        if(on('B')){ Blk&q=B[FB[s]]; auto&at=BI[s]; int ix[4][4]; for(int a=0;a<4;a++)for(int z=a+1;z<4;z++){int M=1<<a|1<<z; V4 k={min(f4[a],f4[z]),max(f4[a],f4[z]),p2[M],I1[M]-p2[M]}; auto it=at.find(k); if(it==at.end()){fprintf(stderr,"B index\n");exit(1);} ix[a][z]=ix[z][a]=it->second;}
          for(int a=0;a<4;a++)for(int z=0;z<4;z++)if(z!=a){ put(q,ix[a][z],ix[a][z],w*2*2*l2); int c=0; while(c==a||c==z)c++; int d=6-a-z-c; put(q,ix[a][z],ix[a][c],w*4*l3); put(q,ix[a][z],ix[a][d],w*4*l3); put(q,ix[a][z],ix[c][d],w*2); } } }
      else { if(on('I'))un(FI[s].b,-l,1,0); if(on('J'))for(int k=ell(s);k<ell(s)+(s==1?5:3);k++)un(FJ[s*100+k].b,k*(k+1.),-(2*k+1.),1); }
    };
    auto go=[&](int s,int mode){ int suf[17]; suf[16]=0; for(int q=15;q>=0;q--)suf[q]=suf[q+1]+g[q]; double W=C(v,s); function<void(int,int,double)> rec=[&](int q,int left,double w){ if(q==16){leaf(s,w/W,mode);return;} for(int k=max(0,left-suf[q+1]);k<=min(left,g[q]);k++){b[q]=k;rec(q+1,left-k,w*C(g[q],k));} b[q]=0; }; rec(0,s,1.); };
    if(on('L')||on('O')||on('Q')||on('B'))for(int s:cuts)go(s,0); if(on('G')||on('I')||on('J')){go(1,1);go(2,1);}
    // -------- panels, from the greedy tensors
    if(on('H'))for(auto&fh:FH){ int h=fh.first,s=(v-h)/2; double tot=C(v,s); for(int z=0;z<h;z++)tot*=v-s-z; for(int i=0;i<n;i++){ if(!MS[t*n+i])continue; V4 D=ND[i]; auto Q=[&](const V4&b){return &PT[((long)t*nn+node(i,b))*5];};
        V4 b; function<void(int,V4,int,int,double,double)> walk; V4 st; int aE,aF,ab; walk=[&](int k,V4 c,int uE,int uF,double w,double cost){ if(k==h){ V4 cb; for(int z=0;z<4;z++)cb[z]=D[z]-c[z]; double tc=(cost+Q(cb)[0]-MS[t*n+i]*0-0)*w; tc-=0; 
              int bE=n-aE-PC(uE),bF=n-aF-PC(uF),bb=cb[3]; double full=tc; // subtract the constant 1 (mass of the ordered pairs)
              full-=w*MS[t*n+i]*l2; for(int kb:fh.second.b){Blk&q=B[kb]; auto e=q.at.find(V4{aE,uE,0,0}); if(e==q.at.end())continue; double kd=KT[q.r[0]][q.D[0]][aE][aE][aE]*KT[q.r[1]][q.D[1]][bE][bE][bE]; put(q,e->second,e->second,full*kd/(m-1)); auto ff=q.at.find(V4{aF,uF,0,0}); if(ff==q.at.end())continue; double kc=KT[q.r[0]][q.D[0]][aE][aF][ab]*KT[q.r[1]][q.D[1]][bE][bF][bb]; put(q,e->second,ff->second,full*kc);} return; }
            for(int z=0;z<4;z++)if(c[z]<D[z]){ double co=cost+Q(c)[1+z]*D0(D,c,z); V4 c2=c; c2[z]++; walk(k+1,c2,uE|((z&1)<<k),uF|((z>>1)<<k),w*(D[z]-c[z]),co); } };
        for(b[0]=0;b[0]<=min(s,D[0]);b[0]++)for(b[1]=0;b[1]<=D[1];b[1]++)for(b[2]=0;b[2]<=D[2];b[2]++){b[3]=s-b[0]-b[1]-b[2]; if(b[3]<0||b[3]>D[3])continue; aE=b[1]+b[3];aF=b[2]+b[3];ab=b[3]; double w=1; for(int z=0;z<4;z++)w*=C(D[z],b[z]); walk(0,b,0,0,w/tot,Q(b)[0]);} } }
  }
  FILE*x=fopen((o+".txt").c_str(),"w"); fprintf(x,"%d %d %.17g %d %d %zu\n",n,v,m,Lm,T,B.size()); for(auto&t:ty){for(int q=0;q<16;q++)fprintf(x,"%d ",t[q]); fputc('\n',x);} for(auto&b:B){fprintf(x,"%s|%d|",b.key.c_str(),b.N); for(auto&z:b.ix)fprintf(x,"%d,%d,%d,%d;",z[0],z[1],z[2],z[3]); fputc('\n',x);} fclose(x);
  x=fopen((o+".bin").c_str(),"wb"); fwrite(A.data(),8,A.size(),x); fclose(x);
  if(pt){x=fopen((o+".path").c_str(),"wb"); fwrite(PT.data(),8,PT.size(),x); fclose(x); x=fopen((o+".mass").c_str(),"wb"); for(auto&z:MS)z*=l2; fwrite(MS.data(),8,MS.size(),x); fclose(x);}
}
