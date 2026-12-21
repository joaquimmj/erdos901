// Rows of the triple LP rooted at a vertex x of degree d, with more forms than ../triples_lp/rgen.cpp.
// usage: xgen n v w K d dmin outfile [families=all] [dmax]      conventions of check_root.py:
//   f<j>: f(A)-j ; x: [A is an edge] ; y<j>: deg-j ; r<j>: codeg(root,.)-j ; p<j>: codeg of a pair of other vertices - j ; h: dmax-deg
// Output: outfile.bin (rows const, coefficients), outfile.tag (types, then forms:rb:cells).  The proof is check_root.py / check_joint.py.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <functional>
#include <algorithm>
using namespace std; typedef array<int,5> Ty; int n,v,W; double Cb[64][64],F[64],K,D,DM=-1;
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
// number of (e1,e2,e3) with Venn regions a(123) b(12) c(13) e(23) o1 o2 o3, e_i inside the cells whose bit (4,2,1) is set
static double cnt(const int*c,int a,int b,int cc,int e,int o1,int o2,int o3){
  int c7=c[7],c6=c[6],c5=c[5],c3=c[3],c4=c[4],c2=c[2],c1=c[1]; double r=0,w0=C(c7,a); if(!w0)return 0; c7-=a;
  for(int i=0;i<=b;i++){double w1=C(c7,i)*C(c6,b-i); if(!w1)continue; int d7=c7-i,d6=c6-b+i;
   for(int j=0;j<=cc;j++){double w2=w1*C(d7,j)*C(c5,cc-j); if(!w2)continue; int e7=d7-j,d5=c5-cc+j;
    for(int k=0;k<=e;k++){double w3=w2*C(e7,k)*C(c3,e-k); if(!w3)continue; int f7=e7-k,d3=c3-e+k;
     for(int x=0;x<=o1&&x<=f7;x++)for(int y=0;x+y<=o1&&y<=d6;y++)for(int z=0;x+y+z<=o1&&z<=d5;z++){ double w4=w3*C(f7,x)*C(d6,y)*C(d5,z)*C(c4,o1-x-y-z); if(!w4)continue;
       int P=f7-x+d3,Q=d6-y+c2,R=f7-x+d3+d5-z+c1; for(int m=0;m<=o2;m++) r+=w4*C(P,m)*C(Q,o2-m)*C(R-m,o3); }}}}
  return r*w0;}
map<Ty,int> id; vector<Ty> ty,ot; vector<double> tot; vector<int> ix; vector<int> byM[8]; int N=0;
Ty can(Ty t){ Ty b=t; int p[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; for(auto&q:p){ int m[3]={t[0]>>2&1,t[0]>>1&1,t[0]&1}; int pr[3][3]={{0,t[2],t[3]},{t[2],0,t[4]},{t[3],t[4],0}}; Ty u={m[q[0]]*4+m[q[1]]*2+m[q[2]],t[1],pr[q[0]][q[1]],pr[q[0]][q[2]],pr[q[1]][q[2]]}; if(u<b)b=u;} return b;}
bool okT(const Ty&t){int n1=n-(t[0]>>2&1),n2=n-(t[0]>>1&1),n3=n-(t[0]&1); int r1=n1-t[1]-t[2]-t[3],r2=n2-t[1]-t[2]-t[4],r3=n3-t[1]-t[3]-t[4]; return min({r1,r2,r3})>=0&&t[1]+t[2]+t[3]+t[4]+r1+r2+r3<=W;}
struct Form{char k;int j;}; struct Term{double s;int kind;int mm;}; enum{IN,OUT,HAS};
static void terms(Form f,int root,vector<Term>&t,double&c){
  if(f.k=='f'){c=-f.j; t={{1,IN,1|(root<<1)},{1,OUT,1|((1-root)<<1)}};}
  else if(f.k=='x'){c=0; t={{1,IN,root?2:1}};}                 // |A| = n - root, so inside = equal
  else if(f.k=='y'||f.k=='p'){c=-f.j; t={{1,HAS,3}};}
  else if(f.k=='r'){c=-f.j; t={{1,HAS,2}};}
  else {c=DM; t={{-1,HAS,3}};} }
double *row; struct Cnt{array<int,8> g;double w;};
// merged cells for the free vertices and the distribution of the patterns (sets of edges) of the forced vertices
static void setup(const int*c,const Term*T,int*q,vector<Cnt>&dist){
  fill(q,q+8,0); map<array<int,8>,double> cur; cur[array<int,8>{}]=1;
  for(int k=0;k<8;k++){ int g=0,forced=0; for(int i=0;i<3;i++){int b=k>>(2-i)&1; bool in=T[i].kind==HAS||(T[i].kind==IN?b:!b); if(in)g|=4>>i; if(T[i].kind==HAS&&b)forced|=4>>i;}
    if(!forced){q[g]+=c[k];continue;}
    for(int u=0;u<c[k];u++){ map<array<int,8>,double> nx; for(auto&p:cur)for(int J=0;J<8;J++)if((J&forced)==forced&&!(J&~g)){auto z=p.first; z[J]++; nx[z]+=p.second;} cur=nx; } }
  dist.clear(); for(auto&p:cur)dist.push_back({p.first,p.second}); }
static void tri(double s,const int*c,const Term&a,const Term&b,const Term&e){ Term T[3]={a,b,e}; int q[8]; vector<Cnt> ds; setup(c,T,q,ds);
  for(int M=0;M<8;M++){ if(!(a.mm>>(M>>2&1)&1)||!(b.mm>>(M>>1&1)&1)||!(e.mm>>(M&1)&1))continue;
    for(int h:byM[M]){ const Ty&t=ot[h]; int n1=n-(M>>2&1),n2=n-(M>>1&1),n3=n-(M&1),o1=n1-t[1]-t[2]-t[3],o2=n2-t[1]-t[2]-t[4],o3=n3-t[1]-t[3]-t[4]; double x=0;
      for(auto&z:ds){ auto&g=z.g; int A=t[1]-g[7],B=t[2]-g[6],Cc=t[3]-g[5],E=t[4]-g[3],p1=o1-g[4],p2=o2-g[2],p3=o3-g[1]; if(min({A,B,Cc,E,p1,p2,p3})<0)continue; x+=z.w*cnt(q,A,B,Cc,E,p1,p2,p3); }
      if(x)row[ix[h]]+=s*x/tot[h]; } } }
static int Np(int m1,int m2,int i){return id[can({m1*4+m2*3,i,0,0,n-m2-i})];}
// two edges, attached to the bit positions A and B: treat the third edge as empty
static void pai(double s,const int*c,int A,int B,const Term&a,const Term&b){ int d[8]={0}; for(int k=0;k<8;k++)d[4*(k>>A&1)+2*(k>>B&1)]+=c[k]; Term T[3]={a,b,{1,IN,3}}; int q[8]; vector<Cnt> ds; setup(d,T,q,ds);
  for(int m1=0;m1<2;m1++)for(int m2=0;m2<2;m2++){ if(!(a.mm>>m1&1)||!(b.mm>>m2&1))continue; int n1=n-m1,n2=n-m2; for(int i=max(0,n1+n2-W);i<=min(n1,n2);i++){ double x=0; for(auto&z:ds){auto&g=z.g; int I=i-g[6],p1=n1-i-g[4],p2=n2-i-g[2]; if(min({I,p1,p2})<0)continue; x+=z.w*cnt(q,0,I,0,0,p1,p2,0);} if(x)row[Np(m1,m2,i)]+=s*x/(C(W,n1)*C(n1,i)*C(W-n1,n2-i)); } } }
static double sing(const int*c,int A,const Term&a){int s=0,all=0; for(int k=0;k<8;k++){all+=c[k]; if(k>>A&1)s+=c[k];} double r=0; for(int m=0;m<2;m++)if(a.mm>>m&1){int k=n-m; r+=(m?D:K-D)*(a.kind==IN?C(s,k):a.kind==OUT?C(all-s,k):C(all-s,k-s))/C(W,k);} return r;}
FILE*fo,*ft; long nr=0;
static void product(const int*c,int rb,Form f0,Form f1,Form f2){
  vector<double> rr(N+1,0.); row=rr.data()+1; vector<Term> t[3]; double k[3]; terms(f0,rb>>2&1,t[0],k[0]); terms(f1,rb>>1&1,t[1],k[1]); terms(f2,rb&1,t[2],k[2]);
  double z=k[0]*k[1]*k[2],big=0; for(auto&a:t[0])for(auto&b:t[1])for(auto&e:t[2])tri(a.s*b.s*e.s,c,a,b,e); for(double x:rr)big=max(big,x<0?-x:x);
  for(int q=0;q<3;q++){int A=(q+1)%3,B=(q+2)%3; if(k[q])for(auto&a:t[A])for(auto&b:t[B])pai(k[q]*a.s*b.s,c,2-A,2-B,a,b); if(k[A]*k[B])for(auto&a:t[q])z+=k[A]*k[B]*a.s*sing(c,2-q,a);}
  rr[0]=z; double mx=0; for(double x:rr)mx=max(mx,x<0?-x:x); if(mx<=1e-9*big||mx==0)return; for(double&x:rr)if((x<0?-x:x)<1e-14*mx)x=0; fwrite(rr.data(),8,N+1,fo); nr++;
  Form f[3]={f0,f1,f2}; string s; for(int i=0;i<3;i++){s+=i?",":""; s+=f[i].k; if(f[i].k!='x'&&f[i].k!='h')s+=to_string(f[i].j);} fprintf(ft,"%s:%d:%d,%d,%d,%d,%d,%d,%d,%d\n",s.c_str(),rb,c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7]); }
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);int w=atoi(av[3]);K=atof(av[4]);D=atof(av[5]);int d0=atoi(av[6]); W=v-1; string o=av[7]; const char*fam=ac>8?av[8]:"all"; bool hi=ac>9; if(hi)DM=atof(av[9]); auto on=[&](const char*s){return !strcmp(fam,"all")||strstr(fam,s);};
  F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  for(int m=0;m<8;m++)for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int c=0;c<=n;c++)for(int e=0;e<=n;e++){Ty t={m,a,b,c,e}; if(!okT(t))continue; Ty u=can(t); if(!id.count(u)){id[u]=N++;ty.push_back(u);} byM[m].push_back(ot.size()); ot.push_back(t); ix.push_back(id[u]);
     int n1=n-(m>>2&1),n2=n-(m>>1&1),n3=n-(m&1),o1=n1-a-b-c,o2=n2-a-b-e,o3=n3-a-c-e,o0=W-a-b-c-e-o1-o2-o3; tot.push_back(F[W]/F[a]/F[b]/F[c]/F[e]/F[o1]/F[o2]/F[o3]/F[o0]);}
  fo=fopen((o+".bin").c_str(),"wb"); ft=fopen((o+".tag").c_str(),"w"); fprintf(ft,"%d\n",N); for(auto&t:ty)fprintf(ft,"%d %d %d %d %d\n",t[0],t[1],t[2],t[3],t[4]);
  auto good=[&](Form f,int s,int r){ if(f.k=='f'){int S=s+r; return min(S,v-S)>=v/2-w;} if(f.k=='x')return s==n-r; return s==(f.k=='p'?2:1)&&!r; };
  auto enumr=[&](vector<array<Form,3>> L,vector<int> RB,int sym){ // sym: 0 none; 1 swap last two; 2 all perms ; 3: A0=A1
    for(int rb:RB){ int c[8]; Form f0=L[0][0],f1=L[0][1],f2=L[0][2];
      for(int s0=0;s0<=W;s0++){ if(!good(f0,s0,rb>>2&1))continue; for(c[4]=0;c[4]<=s0;c[4]++)for(c[5]=0;c[4]+c[5]<=s0;c[5]++)for(c[6]=0;c[4]+c[5]+c[6]<=s0;c[6]++){ c[7]=s0-c[4]-c[5]-c[6]; if(sym==3&&(c[4]||c[5]))continue; int R=W-s0;
        for(c[2]=0;c[2]<=R;c[2]++)for(c[3]=0;c[2]+c[3]<=R;c[3]++){ if(sym==3&&(c[2]||c[3]))continue; if(!good(f1,c[6]+c[7]+c[2]+c[3],rb>>1&1))continue; for(c[1]=0;c[1]+c[2]+c[3]<=R;c[1]++){ c[0]=R-c[1]-c[2]-c[3]; if(!good(f2,c[1]+c[3]+c[5]+c[7],rb&1))continue;
          if(sym==1){ if(make_pair(c[5],c[1])>make_pair(c[6],c[2]))continue; }
          if(sym==2){ bool can_=true; int p[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; for(auto&q:p){ for(int k=0;k<8;k++){int b[3]={k>>2&1,k>>1&1,k&1}; int x=c[b[q[0]]*4+b[q[1]]*2+b[q[2]]]; if(x<c[k]){can_=false;break;} if(x>c[k])break;} if(!can_)break; } if(!can_)continue; }
          for(auto&l:L)product(c,rb,l[0],l[1],l[2]); } } } } } };
  auto Fk=[&](int k){return Form{'f',k};}; Form f=Fk(1),X={'x',0};
  if(on("C"))enumr({{f,f,f}},{7},2);
  vector<array<Form,3>> L; for(int k=1;k<=5;k++)L.push_back({Fk(k),Fk(k+1),f}); if(on("D"))enumr(L,{7},3);
  if(on("Q"))for(int b=0;b<2;b++)enumr({{X,f,f}},{3|b<<2},1);
  for(int b=0;b<2;b++){L.clear(); for(int k=1;k<=5;k++)L.push_back({Fk(k),Fk(k+1),X}); if(on("I"))enumr(L,{6|b},3);}
  if(on("P"))for(int b=0;b<2;b++)for(int b2=0;b2<=b;b2++)enumr({{X,X,f}},{b<<2|b2<<1|1},b==b2?0:0);
  vector<Form> Z; if(d0>0&&on("y"))Z.push_back({'y',d0}); if(on("r"))Z.push_back({'r',1}); if(on("p"))Z.push_back({'p',1}); if(hi)Z.push_back({'h',0});
  for(size_t i=0;i<Z.size();i++){ Form z=Z[i]; if(on("1")){enumr({{z,f,f}},{3},1); for(int b=0;b<2;b++){enumr({{X,z,f}},{b<<2|1},0); for(int b2=0;b2<=b;b2++)enumr({{X,X,z}},{b<<2|b2<<1},0);}}
    if(on("2"))for(size_t j=i;j<Z.size();j++){ enumr({{z,Z[j],f}},{1},0); for(int b=0;b<2;b++)enumr({{X,z,Z[j]}},{b<<2},0); if(on("3"))for(size_t k=j;k<Z.size();k++)enumr({{z,Z[j],Z[k]}},{0},0); } }
  if(on("J")){ // consecutive integers on the same set, times one form
    vector<array<int,3>> B; if(on("y"))B.push_back({'y',max(d0,1),9}); if(on("r"))B.push_back({'r',1,4}); if(on("p"))B.push_back({'p',1,3});
    for(auto&b:B){ vector<Form> G={f,X}; for(auto&z:Z)G.push_back(z); for(size_t g=0;g<G.size();g++){ L.clear(); for(int k=0;k<b[2];k++)L.push_back({Form{(char)b[0],b[1]+k},Form{(char)b[0],b[1]+k+1},G[g]}); if(g==0)enumr(L,{1},3); else if(g==1)enumr(L,{0,1},3); else enumr(L,{0},3); } } }
  fclose(fo);fclose(ft); fprintf(stderr,"types %d rows %ld\n",N,nr);
}
