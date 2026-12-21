// LP on ordered quadruples of edges.  usage: q4 n v w outfile fam part parts
// Unknown Q[t] = number of ordered quadruples (e1..e4) of EXACT Venn type t (up to S_4).  Each row: E over relabellings of a nonnegative
// product: x_e.. (edges fixed on blocks), and a polynomial in f(S), f(U).  Row = k0 + k1 K + coef.Q
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
using namespace std; typedef array<signed char,16> Ty; int n,v; double Cb[64][64],F[64];
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
struct Ot{Ty t;int id;}; vector<Ot> L[5]; map<Ty,int> id; vector<Ty> ty; 
Ty perm(const Ty&t,const int*p){Ty u;u.fill(0); for(int m=1;m<16;m++){int q=0; for(int i=0;i<4;i++)if(m>>i&1)q|=1<<p[i]; u[q]=t[m];} return u;}
Ty can(const Ty&t){ int p[4]={0,1,2,3}; Ty b=t; do{Ty u=perm(t,p); if(u>b)b=u;}while(next_permutation(p,p+4)); return b;}
void enumTypes(int m,vector<Ty>&out){ // ordered types of m edges
  out.clear(); Ty z; z.fill(0); z[1]=n; out.push_back(z);
  for(int e=1;e<m;e++){ vector<Ty> nx; int R=1<<e; for(auto&t:out){ int used=0; for(int q=1;q<R;q++)used+=t[q]; vector<int> x(R,0); 
      // distribute n vertices of new edge among regions 1..R-1 and outside
      auto rec=[&](auto&&self,int q,int left,Ty u)->void{ if(q==R){ if(used+left<=v){u[R]=left; nx.push_back(u);} return;} for(int k=0;k<=min<int>(left,t[q]);k++){Ty w=u; w[q]=t[q]-k; w[q|R]=k; self(self,q+1,left-k,w);} };
      rec(rec,1,n,t); } out=nx; } }
struct Blk{int c[4];}; // cells 2*(in S)+(in U)
// probability that a block with cells c, containing k[a][b] constrained vertices: a in {0 out S,1 in S,2 free}, b likewise
static double pb(const int*c,const int k[3][3],int tot){ int N=c[0]+c[1]+c[2]+c[3]; int r3=c[3]-k[1][1],r2=c[2]-k[1][0],r1=c[1]-k[0][1],r0=c[0]-k[0][0]; if(min({r0,r1,r2,r3})<0)return 0; int s1=k[1][2],s0=k[0][2],u1=k[2][1],u0=k[2][0]; int fr=N-tot; double S=0;
  for(int a=0;a<=s1;a++){ int x3=r3-a,x2=r2-(s1-a); if(x3<0||x2<0)continue; double wa=C(s1,a); for(int b=0;b<=s0;b++){ int x1=r1-b,x0=r0-(s0-b); if(x1<0||x0<0)continue; double wb=wa*C(s0,b);
    for(int d=0;d<=u1;d++){ int y3=x3-d,y1=x1-(u1-d); if(y3<0||y1<0)continue; double wd=wb*C(u1,d); for(int e=0;e<=u0;e++){ int y2=x2-e,y0=x0-(u0-e); if(y2<0||y0<0)continue; S+=wd*C(u0,e)*F[fr]/(F[y0]*F[y1]*F[y2]*F[y3]); } } } }
  return S*F[c[0]]*F[c[1]]*F[c[2]]*F[c[3]]/F[N]; }
int N; vector<double> row; double k0,k1;
// add s * E[ prod over nx fixed edges (blocks) * f(S)^a * f(U)^b ] ; blocks: 2^nx, bk[q] cells ; edges 0..nx-1 are the x edges
void addterm(double s,int nx,const Blk*bk,int a,int b){ int m=nx+a+b; if(m==0){k0+=s;return;} int BS=1<<nx; double ex; // normalisation: P(x edges on their blocks)
  int bz[8]; for(int q=0;q<BS;q++)bz[q]=bk[q].c[0]+bk[q].c[1]+bk[q].c[2]+bk[q].c[3];
  if(m==1&&nx==0){ int S=a?bk[0].c[2]+bk[0].c[3]:bk[0].c[1]+bk[0].c[3]; k1+=s*(C(S,n)+C(v-S,n))/C(v,n); return; }
  int ns=a+b; for(auto&o:L[m]){ const Ty&t=o.t; if(nx>1){ bool ok=true; for(int q=1;q<BS&&ok;q++){int z=0; for(int r=0;r<(1<<ns);r++)z+=t[q|r<<nx]; ok=z==bz[q];} if(!ok)continue; }
    double tot=0; for(int g=0;g<(1<<ns);g++){ int gs=g&((1<<a)-1),gu=g>>a; double p=1; for(int q=0;q<BS&&p;q++){ int k[3][3]={{0}}; int cn=0; for(int r=(q?0:1);r<(1<<ns);r++){ int z=t[q|r<<nx]; if(!z)continue; if(r==0)continue; int rs=r&((1<<a)-1),ru=r>>a; 
          int A=rs==0?2:((rs&gs)==rs?1:((rs&gs)==0?0:3)),B=ru==0?2:((ru&gu)==ru?1:((ru&gu)==0?0:3)); if(A==3||B==3){p=0;break;} k[A][B]+=z; cn+=z; } if(p)p*=pb(bk[q].c,k,cn);} tot+=p; }
    if(tot)row[o.id]+=s*tot; } }
FILE*fo,*ft; long nr=0,cc=0; int part,parts;
typedef vector<double> Po; // polynomial in f, low to high
Po mul(const Po&a,const Po&b){Po c(a.size()+b.size()-1,0.); for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j]+=a[i]*b[j]; return c;}
Po two(int k){return Po{(double)k*(k+1),-(2.*k+1),1};} Po one(){return Po{-1,1};}
void emit(const string&tag,int nx,const Blk*bk,const Po&p,const Po&q){ if(cc++%parts!=part)return; row.assign(N,0.);k0=k1=0; for(size_t i=0;i<p.size();i++)for(size_t j=0;j<q.size();j++)if(p[i]*q[j])addterm(p[i]*q[j],nx,bk,i,j);
  double mx=0; for(double x:row)mx=max(mx,fabs(x)); if(mx==0)return; fwrite(&k0,8,1,fo);fwrite(&k1,8,1,fo);fwrite(row.data(),8,N,fo); fprintf(ft,"%s:",tag.c_str()); for(int q=0;q<(1<<nx);q++)fprintf(ft,"%d,%d,%d,%d;",bk[q].c[0],bk[q].c[1],bk[q].c[2],bk[q].c[3]); fputc('\n',ft); nr++; }
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);int w=atoi(av[3]);string o=av[4]; const char*fam=av[5]; part=atoi(av[6]);parts=atoi(av[7]); auto on=[&](const char*s){return strstr(fam,s)!=0;};
  F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  vector<Ty> T; enumTypes(4,T); for(auto&t:T){Ty u=can(t); auto it=id.find(u); int k; if(it==id.end()){k=ty.size();id[u]=k;ty.push_back(u);}else k=it->second; L[4].push_back({t,k});} N=ty.size();
  for(int m=1;m<4;m++){ enumTypes(m,T); for(auto&t:T){ Ty u; u.fill(0); for(int q=1;q<(1<<m);q++){int z=q; if(q>>(m-1)&1)for(int e=m;e<4;e++)z|=1<<e; u[z]=t[q];} L[m].push_back({t,id[can(u)]}); } }
  if(part==0){FILE*g=fopen((o+".types").c_str(),"w"); fprintf(g,"%d\n",N); for(int m=1;m<=4;m++){ for(auto&x:L[m]){fprintf(g,"%d %d",m,x.id); for(int q=1;q<16;q++)fprintf(g," %d",x.t[q]); fputc('\n',g);} } fclose(g);}
  char nm[99]; sprintf(nm,".%d",part); fo=fopen((o+nm+".bin").c_str(),"wb"); ft=fopen((o+nm+".tag").c_str(),"w"); int lo=v/2-w; auto bal=[&](int s){return min(s,v-s)>=lo;};
  int KM=4; vector<pair<string,Po>> P2,P3,P4; for(int k=1;k<=KM;k++){P2.push_back({"b"+to_string(k),two(k)}); P3.push_back({"ab"+to_string(k),mul(one(),two(k))}); for(int l=k;l<=KM;l++)P4.push_back({"b"+to_string(k)+to_string(l),mul(two(k),two(l))});} P2.push_back({"b0",two(0)}); // b0: f(f-1)
  // f^4 , (S;U)
  if(on("A"))for(int s=lo;s<=v/2;s++){ Blk b={{v-s,0,s,0}}; for(auto&p:P4)emit("A"+p.first,0,&b,p.second,Po{1}); for(auto&p:P3)emit("A"+p.first,0,&b,p.second,Po{1}); }
  if(on("B"))for(int s=lo;s<=v/2;s++)for(int u=lo;u<=v-lo;u++)for(int x=max(0,s+u-v);x<=min(s,u);x++){ Blk b={{v-s-u+x,u-x,s-x,x}}; 
      if(2*u<=v){ if(u>=s&&2*x>=0)for(int k=1;k<=KM;k++)for(int l=1;l<=KM;l++)emit("B"+to_string(k)+to_string(l),0,&b,two(k),two(l)); }
      for(int k=1;k<=KM;k++){emit("Bc"+to_string(k),0,&b,mul(one(),two(k)),one()); emit("Bd"+to_string(k),0,&b,two(k),one());} }
  if(on("X"))for(int s=lo;s<=v-lo;s++)for(int a=max(0,s-(v-n));a<=min(n,s);a++){ if(2*s==v?2*a>n:2*s>v)continue; Blk b[2]={{{v-n-s+a,0,s-a,0}},{{n-a,0,a,0}}}; for(int k=1;k<=KM;k++){emit("Xc"+to_string(k),1,b,mul(one(),two(k)),Po{1}); emit("Xb"+to_string(k),1,b,two(k),Po{1});} }
  if(on("Y"))for(int i=max(0,2*n-v);i<=n;i++){ int o0=v-2*n+i; for(int a=0;a<=i;a++)for(int b1=0;b1<=n-i;b1++)for(int b2=0;b2<=b1;b2++)for(int z=0;z<=o0;z++){ int s=a+b1+b2+z; if(!bal(s))continue; Blk b[4]={{{o0-z,0,z,0}},{{n-i-b1,0,b1,0}},{{n-i-b2,0,b2,0}},{{i-a,0,a,0}}}; if(2*s>v)continue; for(int k=1;k<=KM;k++)emit("Y"+to_string(k),2,b,two(k),Po{1}); emit("Ya",2,b,one(),Po{1}); } }
  if(on("Z"))for(int s=lo;s<=v/2;s++)for(int a=0;a<=min(n,s);a++)for(int s1=0;s1<=n;s1++) for(int x=0;x<=min(a,s1);x++){ if(n-a-s1+x<0)continue; int S1=s-a; for(int u=lo;u<=v-lo;u++){ int U1=u-s1; if(U1<0||U1>v-n)continue; for(int y=max(0,S1+U1-(v-n));y<=min(S1,U1);y++){ if(v-n-S1-U1+y<0)continue; Blk b[2]={{{v-n-S1-U1+y,U1-y,S1-y,y}},{{n-a-s1+x,s1-x,a-x,x}}}; for(int k=1;k<=KM;k++)emit("Z"+to_string(k),1,b,two(k),one()); } } }
  fclose(fo);fclose(ft); fprintf(stderr,"N %d ordered %zu rows %ld\n",N,L[4].size(),nr);
}
