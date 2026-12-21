// Two-root version of rgen.cpp: roots x (bit 0) and y (bit 1), degrees dx, dy, codegree c.
// usage: rgen2 n v w K dx dy c d0 D outfile fam part parts ; masks are 2 bits per edge, m = 16 m1 + 4 m2 + m3 ; W = v-2
// Unknowns: number of ordered edge triples by (root membership; exact Venn type on the other v-2 vertices), up to S_3.
// Every row is E over relabellings of the v-1 other vertices of a product of three linear forms, each >= 0 (or a pair (f-k)(f-k-1)):
//   f: f(S)-1 ; x: 1[A is an edge] ; y: deg(y)-d0 ; r: codeg(x,y)-1.   Row = const + coef.T >= 0.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
using namespace std; typedef array<int,5> Ty; /* mask m1m2m3, 123,12,13,23 */ int n,v,W; double Cb[64][64],F[64];
inline int pc(int m){return (m&1)+(m>>1&1);}
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
static double cnt(const int*c,const Ty&t){ int n1=n-pc(t[0]>>4&3),n2=n-pc(t[0]>>2&3),n3=n-pc(t[0]&3);
  int c7=c[7],c6=c[6],c5=c[5],c3=c[3],c4=c[4],c2=c[2],c1=c[1]; int o1=n1-t[1]-t[2]-t[3],o2=n2-t[1]-t[2]-t[4],o3=n3-t[1]-t[3]-t[4];
  double r=0,w0=C(c7,t[1]); if(!w0)return 0; c7-=t[1];
  for(int i=0;i<=t[2];i++){double w1=C(c7,i)*C(c6,t[2]-i); if(!w1)continue; int d7=c7-i,d6=c6-t[2]+i;
   for(int j=0;j<=t[3];j++){double w2=w1*C(d7,j)*C(c5,t[3]-j); if(!w2)continue; int e7=d7-j,d5=c5-t[3]+j;
    for(int k=0;k<=t[4];k++){double w3=w2*C(e7,k)*C(c3,t[4]-k); if(!w3)continue; int f7=e7-k,d3=c3-t[4]+k;
     for(int x=0;x<=o1&&x<=f7;x++)for(int y=0;x+y<=o1&&y<=d6;y++)for(int z=0;x+y+z<=o1&&z<=d5;z++){ double w4=w3*C(f7,x)*C(d6,y)*C(d5,z)*C(c4,o1-x-y-z); if(!w4)continue;
       int P=f7-x+d3,Q=d6-y+c2,R=f7-x+d3+d5-z+c1; for(int m=0;m<=o2;m++) r+=w4*C(P,m)*C(Q,o2-m)*C(R-m,o3); }}}}
  return r*w0;}
map<Ty,int> id; vector<Ty> ty,ot; vector<double> tot; vector<int> ix; vector<int> byM[64]; int N=0; double K,DM,cn[4];
Ty can(Ty t){ Ty b=t; int p[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; for(auto&q:p){ int m[3]={t[0]>>4&3,t[0]>>2&3,t[0]&3}; int pr[3][3]={{0,t[2],t[3]},{t[2],0,t[4]},{t[3],t[4],0}}; Ty u={m[q[0]]*16+m[q[1]]*4+m[q[2]],t[1],pr[q[0]][q[1]],pr[q[0]][q[2]],pr[q[1]][q[2]]}; if(u<b)b=u;} return b;}
bool okT(const Ty&t){int n1=n-pc(t[0]>>4&3),n2=n-pc(t[0]>>2&3),n3=n-pc(t[0]&3); int r1=n1-t[1]-t[2]-t[3],r2=n2-t[1]-t[2]-t[4],r3=n3-t[1]-t[3]-t[4]; return min({r1,r2,r3})>=0&&t[1]+t[2]+t[3]+t[4]+r1+r2+r3<=W;}
struct Form{ char k; int j; }; // kinds f,x,y,r ; j integer shift for f ; x: root bit j
// terms: list of (sign, complement?, allowed m mask bit0: m=0 ok, bit1: m=1 ok) ; const
struct Term{double s;int comp;int mm;}; // mm: bit mu set if root mask mu is allowed
static int subs(int r){int z=0; for(int m=0;m<4;m++)if((m&~r)==0)z|=1<<m; return z;}
static void terms(Form f,int root,vector<Term>&t,double&c){ // root: mask of the roots lying in A
  if(f.k=='f'){c=-f.j; t={{1,0,subs(root)},{1,1,subs(3&~root)}};}
  else if(f.k=='x'){c=0; t={{1,0,1<<root}};}
  else if(f.k=='y'){c=K-(double)f.j; t={{-1,1,15}};}
  else if(f.k=='h'){c=DM-K; t={{1,1,15}};}
  else if(f.k=='r'){c=cn[1]+cn[3]-1; t={{-1,1,(1<<1)|(1<<3)}};}
  else {c=cn[2]+cn[3]-1; t={{-1,1,(1<<2)|(1<<3)}};} }          // s: codeg(y,.)-1
double *row; double cst;
static void tri(double s,const int*c,const Term&a,const Term&b,const Term&e){ int g=(a.comp<<2)|(b.comp<<1)|e.comp; int d[8]; for(int k=0;k<8;k++)d[k]=c[k^g^0];
  // want edge i in cells whose bit i is 1 after flipping
  int q[8]; for(int k=0;k<8;k++)q[k]=c[k^g]; for(int M=0;M<64;M++){ if(!(a.mm>>(M>>4&3)&1)||!(b.mm>>(M>>2&3)&1)||!(e.mm>>(M&3)&1))continue; for(int h:byM[M]){double x=cnt(q,ot[h]); if(x)row[ix[h]]+=s*x/tot[h];} } }
static int Np(int m1,int m2,int i){return id[can({m1*16+m2*5,i,0,0,n-pc(m2)-i})];}
static void pai(double s,const int*c,int A,int B,const Term&a,const Term&b){ // A,B bit positions
  int d[4]={0,0,0,0}; for(int k=0;k<8;k++)d[2*((k>>A&1)^a.comp)+((k>>B&1)^b.comp)]+=c[k];
  for(int m1=0;m1<4;m1++)for(int m2=0;m2<4;m2++){ if(!(a.mm>>m1&1)||!(b.mm>>m2&1))continue; int n1=n-pc(m1),n2=n-pc(m2); for(int i=max(0,n1+n2-W);i<=min(n1,n2);i++){ double x=0; for(int j=0;j<=n1-i;j++)x+=C(d[3],i)*C(d[3]-i,j)*C(d[2],n1-i-j)*C(d[3]-i-j+d[1],n2-i); if(x)row[Np(m1,m2,i)]+=s*x/(C(W,n1)*C(n1,i)*C(W-n1,n2-i)); } } }
static double sing(const int*c,int A,const Term&a){int s=0; for(int k=0;k<8;k++)if((k>>A&1)^a.comp)s+=c[k]; double r=0; for(int m=0;m<4;m++)if(a.mm>>m&1)r+=cn[m]*C(s,n-pc(m))/C(W,n-pc(m)); return r;}
FILE*fo,*ft; long nr=0;
static void product(const int*c,int rb,Form f0,Form f1,Form f2){ // cells c[4a+2b+e] of W vertices, rb root bits
  vector<double> rr(N+1,0.); row=rr.data()+1; vector<Term> t[3]; double k[3]; terms(f0,rb>>4&3,t[0],k[0]); terms(f1,rb>>2&3,t[1],k[1]); terms(f2,rb&3,t[2],k[2]);
  double z=k[0]*k[1]*k[2]; for(auto&a:t[0])for(auto&b:t[1])for(auto&e:t[2])tri(a.s*b.s*e.s,c,a,b,e);
  for(int q=0;q<3;q++){int A=(q+1)%3,B=(q+2)%3; if(k[q])for(auto&a:t[A])for(auto&b:t[B])pai(k[q]*a.s*b.s,c,2-A,2-B,a,b); if(k[A]*k[B])for(auto&a:t[q])z+=k[A]*k[B]*a.s*sing(c,2-q,a);}
  rr[0]=z; double mx=0; for(double x:rr)mx=max(mx,x<0?-x:x); if(mx==0)return; fwrite(rr.data(),8,N+1,fo); nr++;
  fprintf(ft,"%c%d,%c%d,%c%d:%d:%d,%d,%d,%d,%d,%d,%d,%d\n",f0.k,f0.j,f1.k,f1.j,f2.k,f2.j,rb,c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7]); }
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);int w=atoi(av[3]);K=atof(av[4]);double dx=atof(av[5]),dy=atof(av[6]),co=atof(av[7]);int d0=atoi(av[8]);DM=atof(av[9]); W=v-2; string o=av[10]; const char*fam=av[11]; int part=atoi(av[12]),parts=atoi(av[13]); auto on=[&](const char*s){return strstr(fam,s)!=0;};
  cn[3]=co;cn[1]=dx-co;cn[2]=dy-co;cn[0]=K-dx-dy+co;
  F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  for(int m=0;m<64;m++)for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int c=0;c<=n;c++)for(int e=0;e<=n;e++){Ty t={m,a,b,c,e}; if(!okT(t))continue; Ty u=can(t); if(!id.count(u)){id[u]=N++;ty.push_back(u);} byM[m].push_back(ot.size()); ot.push_back(t); ix.push_back(id[u]);
     int n1=n-pc(m>>4&3),n2=n-pc(m>>2&3),n3=n-pc(m&3),o1=n1-a-b-c,o2=n2-a-b-e,o3=n3-a-c-e,o0=W-a-b-c-e-o1-o2-o3; tot.push_back(F[W]/F[a]/F[b]/F[c]/F[e]/F[o1]/F[o2]/F[o3]/F[o0]);}
  fo=fopen((o+".bin").c_str(),"wb"); ft=fopen((o+".tag").c_str(),"w"); fprintf(ft,"%d\n",N); for(auto&t:ty)fprintf(ft,"%d %d %d %d %d\n",t[0],t[1],t[2],t[3],t[4]);
  // size conditions per kind (size among the W others, root bit)
  auto good=[&](Form f,int s,int r){ if(f.k=='f'){int S=s+pc(r); return min(S,v-S)>=v/2-w;} if(f.k=='x')return s==n-pc(r); return s==1&&!r; };
  long cc=0; auto enumr=[&](vector<array<Form,3>> L,vector<int> RB,int sym){ // sym: 0 none; 1 swap last two; 2 all perms ; 3: A=B (cells with bit2!=bit1 empty)
    for(int rb:RB){ int c[8]; Form f0=L[0][0],f1=L[0][1],f2=L[0][2];
      for(int s0=0;s0<=W;s0++){ if(!good(f0,s0,rb>>4&3))continue; for(c[4]=0;c[4]<=s0;c[4]++)for(c[5]=0;c[4]+c[5]<=s0;c[5]++)for(c[6]=0;c[4]+c[5]+c[6]<=s0;c[6]++){ c[7]=s0-c[4]-c[5]-c[6]; if(sym==3&&(c[4]||c[5]))continue; int R=W-s0;
        for(c[2]=0;c[2]<=R;c[2]++)for(c[3]=0;c[2]+c[3]<=R;c[3]++){ if(sym==3&&(c[2]||c[3]))continue; if(!good(f1,c[6]+c[7]+c[2]+c[3],rb>>2&3))continue; for(c[1]=0;c[1]+c[2]+c[3]<=R;c[1]++){ c[0]=R-c[1]-c[2]-c[3]; if(!good(f2,c[1]+c[3]+c[5]+c[7],rb&3))continue;
          if(sym==1){ if(make_pair(c[5],c[1])>make_pair(c[6],c[2]))continue; }
          if(sym==2){ bool can_=true; int p[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; for(auto&q:p){ for(int k=0;k<8;k++){int b[3]={k>>2&1,k>>1&1,k&1}; int x=c[b[q[0]]*4+b[q[1]]*2+b[q[2]]]; if(x<c[k]){can_=false;break;} if(x>c[k])break;} if(!can_)break; } if(!can_)continue; }
          if(cc++%parts!=part)continue; for(auto&l:L)product(c,rb,l[0],l[1],l[2]); } } } } } };
  auto Fk=[&](int k){return Form{'f',k};}; Form f=Fk(1),X={'x',0}; vector<Form> ZZ={{'y',d0},{'r',0},{'s',0},{'h',0}}; auto RB=[](int a,int b,int c){return a*16+b*4+c;};
  // f sets contain x (complement); y in or out: root mask 1 or 3
  if(on("C")){ for(int a:{1,3}){enumr({{f,f,f}},{RB(a,a,a)},2); enumr({{f,f,f}},{RB(a,4-a,4-a)},1);} }
  vector<array<Form,3>> L; for(int k=1;k<=4;k++)L.push_back({Fk(k),Fk(k+1),f}); if(on("D"))for(int a:{1,3})for(int b:{1,3})enumr(L,{RB(a,a,b)},3);
  if(on("Q"))for(int m=0;m<4;m++){for(int a:{1,3})enumr({{X,f,f}},{RB(m,a,a)},1); enumr({{X,f,f}},{RB(m,1,3)},0);}
  L.clear(); for(int k=1;k<=4;k++)L.push_back({Fk(k),Fk(k+1),X}); if(on("I"))for(int m=0;m<4;m++)for(int a:{1,3})enumr(L,{RB(a,a,m)},3);
  if(on("P"))for(int m=0;m<4;m++)for(int q=0;q<=m;q++)for(int a:{1,3})enumr({{X,X,f}},{RB(m,q,a)},0);
  if(on("Z")){ for(size_t i=0;i<ZZ.size();i++){ Form z=ZZ[i]; for(int a:{1,3})enumr({{z,f,f}},{RB(0,a,a)},1); enumr({{z,f,f}},{RB(0,1,3)},0);
      for(int m=0;m<4;m++){ for(int a:{1,3})enumr({{X,z,f}},{RB(m,0,a)},0); for(int q=0;q<=m;q++)enumr({{X,X,z}},{RB(m,q,0)},0); for(size_t j=i;j<ZZ.size();j++)enumr({{X,z,ZZ[j]}},{RB(m,0,0)},0); }
      for(size_t j=i;j<ZZ.size();j++){ for(int a:{1,3})enumr({{z,ZZ[j],f}},{RB(0,0,a)},0); for(size_t l=j;l<ZZ.size();l++)enumr({{z,ZZ[j],ZZ[l]}},{0},0); } }
    for(int k=1;k<=4;k++){ Form a={'y',k+d0-1},b={'y',k+d0}; for(int q:{1,3})enumr({{a,b,f}},{q},3); for(int m=0;m<4;m++)enumr({{a,b,X}},{m},3); } }
  fclose(fo);fclose(ft); fprintf(stderr,"types %d rows %ld\n",N,nr);
}
