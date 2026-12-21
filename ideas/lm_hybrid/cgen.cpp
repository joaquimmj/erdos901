// Extra rows of the rooted triple LP (unknowns of ../triples_lp/rgen.cpp) for a hypergraph with every codegree in [1,H] and every degree in [d0,DM]:
// averages of products of three nonnegative linear forms, at least one of which is  c_A-1  or  H-c_A  for a pair A={p,q} (or {x,q}, x = root).
//   x_E (f(S)-1) z ,  (f(S)-1)(f(S')-1) z ,  (f(S)-1) z z' (same A) ,  x_E z z' (two different pairs, or a pair and a degree).
// usage: cgen n v w K d d0 DM H out        ; same output format as rgen
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
using namespace std; typedef array<int,5> Ty; int n,v,W,N=0; double Cb[64][64],F[64],K,D; int d0,DM,Hm;
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
map<Ty,int> id; vector<Ty> ty,ot; vector<double> tot; vector<int> ix; vector<int> byM[8];
Ty can(Ty t){ Ty b=t; int p[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; for(auto&q:p){ int m[3]={t[0]>>2&1,t[0]>>1&1,t[0]&1}; int pr[3][3]={{0,t[2],t[3]},{t[2],0,t[4]},{t[3],t[4],0}}; Ty u={m[q[0]]*4+m[q[1]]*2+m[q[2]],t[1],pr[q[0]][q[1]],pr[q[0]][q[2]],pr[q[1]][q[2]]}; if(u<b)b=u;} return b;}
bool okT(const Ty&t){int n1=n-(t[0]>>2&1),n2=n-(t[0]>>1&1),n3=n-(t[0]&1); int r1=n1-t[1]-t[2]-t[3],r2=n2-t[1]-t[2]-t[4],r3=n3-t[1]-t[3]-t[4]; return min({r1,r2,r3})>=0&&t[1]+t[2]+t[3]+t[4]+r1+r2+r3<=W;}
// number of placements of a triple of type t with e_j inside X_j ; c[mask] = number of vertices with membership mask (bit 2: X_1)
double cnt(const int*c,const Ty&t){ int k[8]={0}; k[7]=t[1];k[6]=t[2];k[5]=t[3];k[3]=t[4]; k[4]=n-(t[0]>>2&1)-t[1]-t[2]-t[3]; k[2]=n-(t[0]>>1&1)-t[1]-t[2]-t[4]; k[1]=n-(t[0]&1)-t[1]-t[3]-t[4];
  // fill the Venn regions 7,6,5,3,4,2,1 from the vertices whose mask contains the region ; state = remaining numbers of masks 7,6,5,3 (4,2,1 are touched last)
  static map<array<int,7>,double> S,Q; S.clear(); S[{c[7],c[6],c[5],c[3],c[4],c[2],c[1]}]=1; static const int M[7]={7,6,5,3,4,2,1};
  for(int r:M){ if(!k[r])continue; Q.clear(); int s[4],ns=0; for(int j=0;j<7;j++)if((M[j]&r)==r)s[ns++]=j;
    for(auto&z:S){ array<int,7> a=z.first; if(ns==1){double w=C(a[s[0]],k[r]); if(w){a[s[0]]-=k[r]; Q[a]+=w*z.second;}}
      else if(ns==2){for(int i=0;i<=k[r];i++){double w=C(a[s[0]],i)*C(a[s[1]],k[r]-i); if(w){auto b=a; b[s[0]]-=i;b[s[1]]-=k[r]-i; Q[b]+=w*z.second;}}}
      else for(int i=0;i<=k[r];i++)for(int j=0;i+j<=k[r];j++)for(int l=0;i+j+l<=k[r];l++){double w=C(a[s[0]],i)*C(a[s[1]],j)*C(a[s[2]],l)*C(a[s[3]],k[r]-i-j-l); if(w){auto b=a; b[s[0]]-=i;b[s[1]]-=j;b[s[2]]-=l;b[s[3]]-=k[r]-i-j-l; Q[b]+=w*z.second;}} }
    swap(S,Q); if(S.empty())return 0; }
  double x=0; for(auto&z:S)x+=z.second; return x; }
struct Term{double s;int X,mm;}; struct Form{double c;vector<Term> t; string nm;};   // X = bit mask of cells, mm: bit mu = edges with root membership mu allowed
map<array<int,8>,vector<double>> memo;                                             // cells -> values on ot (all masks)
const vector<double>& vals(const array<int,8>&c){ auto it=memo.find(c); if(it!=memo.end())return it->second; vector<double> r(ot.size()); for(size_t h=0;h<ot.size();h++)r[h]=cnt(c.data(),ot[h])/tot[h]; return memo[c]=r; }
int Np(int m1,int m2,int i){return id[can({m1*4+m2*3,i,0,0,n-m2-i})];}
FILE*fo,*ft; long nr=0;
void product(const vector<int>&sz,const Form*f){ vector<double> r(N+1,0.); int nc=sz.size(); r[0]=f[0].c*f[1].c*f[2].c;
  for(auto&a:f[0].t)for(auto&b:f[1].t)for(auto&e:f[2].t){ array<int,8> c{}; for(int j=0;j<nc;j++)c[(a.X>>j&1)*4+(b.X>>j&1)*2+(e.X>>j&1)]+=sz[j]; auto&x=vals(c); double s=a.s*b.s*e.s; for(int M=0;M<8;M++){ if(!(a.mm>>(M>>2&1)&1)||!(b.mm>>(M>>1&1)&1)||!(e.mm>>(M&1)&1))continue; for(int h:byM[M])r[1+ix[h]]+=s*x[h]; } }
  auto size=[&](int X){int s=0; for(int j=0;j<nc;j++)if(X>>j&1)s+=sz[j]; return s;};
  for(int q=0;q<3;q++){ int A=(q+1)%3,B=(q+2)%3; if(f[q].c)for(auto&a:f[A].t)for(auto&b:f[B].t){ int d3=size(a.X&b.X),d2=size(a.X&~b.X),d1=size(b.X&~a.X);
        for(int m1=0;m1<2;m1++)for(int m2=0;m2<2;m2++){ if(!(a.mm>>m1&1)||!(b.mm>>m2&1))continue; int n1=n-m1,n2=n-m2; for(int i=max(0,n1+n2-W);i<=min(n1,n2);i++){ double x=0; for(int j=0;j<=n1-i;j++)x+=C(d3,i)*C(d3-i,j)*C(d2,n1-i-j)*C(d3-i-j+d1,n2-i); if(x)r[1+Np(m1,m2,i)]+=f[q].c*a.s*b.s*x/(C(W,n1)*C(n1,i)*C(W-n1,n2-i)); } } }
    if(f[A].c&&f[B].c)for(auto&a:f[q].t){ int s=size(a.X); double x=0; if(a.mm&1)x+=(K-D)*C(s,n)/C(W,n); if(a.mm&2)x+=D*C(s,n-1)/C(W,n-1); r[0]+=f[A].c*f[B].c*a.s*x; } }
  double mx=0; for(int i=1;i<=N;i++)mx=max(mx,r[i]<0?-r[i]:r[i]); mx*=K*K; if(mx<1e-7&&r[0]>-1e-7)return; for(double&x:r)if((x<0?-x:x)<1e-13*max(mx/K/K,1e-300))x=0; fwrite(r.data(),8,N+1,fo); nr++; fprintf(ft,"%s*%s*%s",f[0].nm.c_str(),f[1].nm.c_str(),f[2].nm.c_str()); for(int s:sz)fprintf(ft,":%d",s); for(int q=0;q<3;q++){fprintf(ft," %g",f[q].c); for(auto&a:f[q].t)fprintf(ft,";%g,%d,%d",a.s,a.X,a.mm);} fprintf(ft,"\n"); }
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);int w=atoi(av[3]);K=atof(av[4]);D=atof(av[5]);d0=atoi(av[6]);DM=atoi(av[7]);Hm=atoi(av[8]);string o=av[9]; W=v-1;
  F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  for(int m=0;m<8;m++)for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int c=0;c<=n;c++)for(int e=0;e<=n;e++){Ty t={m,a,b,c,e}; if(!okT(t))continue; Ty u=can(t); if(!id.count(u)){id[u]=N++;ty.push_back(u);} byM[m].push_back(ot.size()); ot.push_back(t); ix.push_back(id[u]);
     int n1=n-(m>>2&1),n2=n-(m>>1&1),n3=n-(m&1),o1=n1-a-b-c,o2=n2-a-b-e,o3=n3-a-c-e,o0=W-a-b-c-e-o1-o2-o3; tot.push_back(F[W]/F[a]/F[b]/F[c]/F[e]/F[o1]/F[o2]/F[o3]/F[o0]);}
  fo=fopen((o+".bin").c_str(),"wb"); ft=fopen((o+".tag").c_str(),"w"); fprintf(ft,"%d\n",N); for(auto&t:ty)fprintf(ft,"%d %d %d %d %d\n",t[0],t[1],t[2],t[3],t[4]);
  // cells: 0 = p, 1 = q, 2.. = zones. all = mask of all cells
  auto fS=[&](int X,int all){ return Form{-1,{{1,X,1},{1,all&~X,3}},"f"}; };                       // x outside X
  auto xE=[&](int X,int m){ return Form{0,{{1,X,m?2:1}},m?"X":"x"}; };
  auto pr=[&](int P,int Q,int all,int hi){ double s=hi?-1:1; return Form{hi?Hm-K:K-1,{{-s,all&~P,3},{-s,all&~Q,3},{s,all&~(P|Q),3}},hi?"H-c":"c-1"}; };
  auto rt=[&](int Q,int all,int hi){ double s=hi?-1:1; return Form{hi?Hm-D:D-1,{{-s,all&~Q,2}},hi?"H-cx":"cx-1"}; };
  auto dg=[&](int Q,int all,int hi){ double s=hi?-1:1; return Form{hi?DM-K:K-d0,{{-s,all&~Q,3}},hi?"DM-d":"d-d0"}; };
  vector<int> SS; for(int s=0;s<=W;s++)if(min(s,v-s)>=v/2-w)SS.push_back(s);
  // z in {pair p,q ; root pair q} combined with two forms on a 4-zone partition (X, Y): zones 0: X&Y, 1: X only, 2: Y only, 3: none
  auto run=[&](array<int,4> z,int kind,int m){ // kind 0: X edge (root membership m), Y split ; 1: X, Y splits
    for(int a=0;a<4;a++)for(int b=-1;b<4;b++){ if(b>=0&&b<a)continue; auto s=z; s[a]--; if(b>=0)s[b]--; if(*min_element(s.begin(),s.end())<0)continue; vector<int> sz={1,b>=0?1:0,s[0],s[1],s[2],s[3]}; int all=63; auto zone=[&](int i){return i<2;}; auto zy=[&](int i){return i==0||i==2;};
      int X=4|8|(zone(a)?1:0)|(b>=0&&zone(b)?2:0),Y=4|16|(zy(a)?1:0)|(b>=0&&zy(b)?2:0); if(b<0){sz[1]=0;}
      for(int hi=0;hi<2;hi++){ Form f[3]={kind?fS(X,all):xE(X,m),fS(Y,all),b>=0?pr(1,2,all,hi):rt(1,all,hi)}; if(b<0&&!hi)continue; /* cx-1 already in rgen */ product(sz,f); } } };
  for(int m=0;m<2;m++)for(int s:SS)for(int i=0;i<=n-m;i++){ array<int,4> z={i,n-m-i,s-i,W-(n-m)-s+i}; if(*min_element(z.begin(),z.end())<0)continue; run(z,0,m); }
  for(size_t p=0;p<SS.size();p++)for(size_t q=p;q<SS.size();q++)for(int i=0;i<=SS[p];i++){ array<int,4> z={i,SS[p]-i,SS[q]-i,W-SS[p]-SS[q]+i}; if(*min_element(z.begin(),z.end())<0)continue; run(z,1,0); }
  // (f(S)-1) times a product of two forms of the same pair
  for(int s:SS)for(int a=0;a<2;a++)for(int b=-1;b<2;b++){ if(b>=0&&b<a)continue; int z[2]={s,W-s}; z[a]--; if(b>=0)z[b]--; if(min(z[0],z[1])<0)continue; vector<int> sz={1,b>=0?1:0,z[0],z[1]}; int all=15,X=4|(a==0?1:0)|(b==0?2:0);
      for(int j=0;j<=Hm-1;j++){ Form u=b>=0?pr(1,2,all,0):rt(1,all,0),t=u; if(j==0){u=b>=0?pr(1,2,all,0):rt(1,all,0); t=b>=0?pr(1,2,all,1):rt(1,all,1);} else {double base=b>=0?K:D; u.c=base-j; t.c=base-j-1; u.nm="c-"+to_string(j); t.nm="c-"+to_string(j+1);} Form f[3]={fS(X,all),u,t}; product(sz,f); } }
  // x_E times two different pairs, or a pair and a degree: p, q, r in the zones inside / outside E
  for(int m=0;m<2;m++)for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int g=0;g<2;g++){ int z[2]={n-m,W-n+m}; z[a]--;z[b]--;z[g]--; if(min(z[0],z[1])<0)continue; vector<int> sz={1,1,z[0],z[1],1}; int all=31,X=4|(a==0?1:0)|(b==0?2:0)|(g==0?16:0);
      for(int h1=0;h1<2;h1++)for(int h2=0;h2<2;h2++){ Form A=pr(1,2,all,h1); vector<Form> B={pr(2,16,all,h2),dg(16,all,h2),dg(1,all,h2),rt(16,all,h2),rt(1,all,h2)}; for(auto&q:B){Form f[3]={xE(X,m),A,q}; product(sz,f);} } }
  fclose(fo);fclose(ft); fprintf(stderr,"types %d rows %ld memo %zu\n",N,nr,memo.size()); }
