// Cubic rows on three cuts S,T,U given by the 8 cell sizes c[4s+2t+u]. usage: gen3 n v w  (cut sizes within w of v/2)
// output: tag "C:cells" (fS-1)(fT-1)(fU-1); "D<k>:cells" (S=T) (fS-k)(fS-k-1)(fU-1).  "const*K^0" format: k0 k1 coefs => k0 + k1*K + coef.T
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
using namespace std; typedef array<int,4> Ty; int n,v; double Cb[64][64],F[64];
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
double cnt(const int*c,Ty t){ // c[4a+2b+d], a=in A1.. ; number of ordered triples of type t with e_i in A_i
  int c7=c[7],c6=c[6],c5=c[5],c3=c[3],c4=c[4],c2=c[2],c1=c[1]; int o1=n-t[0]-t[1]-t[2],o2=n-t[0]-t[1]-t[3],o3=n-t[0]-t[2]-t[3];
  double r=0,w0=C(c7,t[0]); if(!w0)return 0; c7-=t[0];
  for(int i=0;i<=t[1];i++){double w1=C(c7,i)*C(c6,t[1]-i); if(!w1)continue; int d7=c7-i,d6=c6-t[1]+i;
   for(int j=0;j<=t[2];j++){double w2=w1*C(d7,j)*C(c5,t[2]-j); if(!w2)continue; int e7=d7-j,d5=c5-t[2]+j;
    for(int k=0;k<=t[3];k++){double w3=w2*C(e7,k)*C(c3,t[3]-k); if(!w3)continue; int f7=e7-k,d3=c3-t[3]+k;
     for(int x=0;x<=o1;x++)for(int y=0;x+y<=o1;y++)for(int z=0;x+y+z<=o1;z++){ double w4=w3*C(f7,x)*C(d6,y)*C(d5,z)*C(c4,o1-x-y-z); if(!w4)continue;
       int P=f7-x+d3,Q=d6-y+c2,R=f7-x+d3+d5-z+c1; for(int m=0;m<=o2;m++) r+=w4*C(P,m)*C(Q,o2-m)*C(R-m,o3); }}}}
  return r*w0;}
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);int w=atoi(av[3]); F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  map<Ty,int> id; vector<Ty> ot; auto can=[](Ty t){sort(t.begin()+1,t.end());return t;};
  auto ok=[&](Ty t){int a=t[0],b=t[1],c=t[2],d=t[3];int r1=n-a-b-c,r2=n-a-b-d,r3=n-a-c-d;return min({r1,r2,r3})>=0&&a+b+c+d+r1+r2+r3<=v;};
  int N=0; for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int d=b;d<=n;d++)for(int e=d;e<=n;e++){Ty t={a,b,d,e};if(ok(t))id[t]=N++;}
  for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int d=0;d<=n;d++)for(int e=0;e<=n;e++){Ty t={a,b,d,e};if(ok(t))ot.push_back(t);}
  vector<double> tot; vector<int> ix; for(auto t:ot){int o1=n-t[0]-t[1]-t[2],o2=n-t[0]-t[1]-t[3],o3=n-t[0]-t[2]-t[3],o0=v-t[0]-t[1]-t[2]-t[3]-o1-o2-o3; tot.push_back(F[v]/F[t[0]]/F[t[1]]/F[t[2]]/F[t[3]]/F[o1]/F[o2]/F[o3]/F[o0]); ix.push_back(id[can(t)]);}
  int lo=max(0,v/2-w),hi=v/2; auto Nv=[&](int i){Ty t={i,0,0,n-i};return id[can(t)];};
  auto bal=[&](int s){int m=min(s,v-s);return m>=lo;};
  auto f1=[&](int s){return (C(s,n)+C(v-s,n))/C(v,n);};
  auto f2=[&](vector<double>&r,double k,int c11,int c10,int c01,int c00){ int cc[4]={c00,c01,c10,c11};
    for(int i=max(0,2*n-v);i<=n;i++){double x=0; for(int a=0;a<2;a++)for(int b=0;b<2;b++){int I=cc[2*a+b],A=cc[2*a+1-b],B=cc[2*(1-a)+b]; for(int j=0;j<=n-i;j++)x+=C(I,i)*C(I-i,j)*C(A,n-i-j)*C(I+B-i-j,n-i);} r[Nv(i)]+=k*x/(C(v,n)*C(n,i)*C(v-n,n-i));} };
  auto f3=[&](vector<double>&r,const int*c){ for(int g=0;g<8;g++){int d[8]; for(int k=0;k<8;k++)d[k]=c[k^g^7]; for(size_t q=0;q<ot.size();q++){double x=cnt(d,ot[q]); if(x)r[ix[q]]+=x/tot[q];}} };
  auto pr=[&](const char*tag,const int*c,double k0,double k1,vector<double>&r){ printf("%s:%d,%d,%d,%d,%d,%d,%d,%d %.17g %.17g",tag,c[0],c[1],c[2],c[3],c[4],c[5],c[6],c[7],k0,k1); for(double x:r)printf(" %.17g",x); puts("");};
  int c[8]; // enumerate up to symmetry: canonical under complements and permutations of S,T,U
  static int perms[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; int im[48][8]; int q=0; for(auto&p:perms)for(int g=0;g<8;g++){for(int k=0;k<8;k++){int b[3]={(k>>2)&1,(k>>1)&1,k&1}; im[q][k]=((b[p[0]]<<2)|(b[p[1]]<<1)|b[p[2]])^g;} q++;}
  for(c[0]=0;c[0]<=v;c[0]++)for(c[1]=0;c[1]<=min(c[0],v-c[0]);c[1]++)for(c[2]=0;c[2]<=c[0]&&c[0]+c[1]+c[2]<=v;c[2]++){ int s3=c[0]+c[1]+c[2]; for(c[3]=0;c[3]<=c[0]&&s3+c[3]<=v;c[3]++){ int S0=s3+c[3]; if(!bal(S0))continue;
   for(c[4]=0;c[4]<=c[0]&&S0+c[4]<=v;c[4]++)for(c[5]=0;c[5]<=c[0]&&S0+c[4]+c[5]<=v;c[5]++){ if(!bal(c[0]+c[1]+c[4]+c[5]))continue; for(c[6]=0;c[6]<=c[0]&&S0+c[4]+c[5]+c[6]<=v;c[6]++){ c[7]=v-S0-c[4]-c[5]-c[6]; if(c[7]>c[0]||!bal(c[0]+c[2]+c[4]+c[6]))continue;
    bool canon=true; for(int g=0;g<48&&canon;g++)for(int k=0;k<8;k++){int x=c[im[g][k]]; if(x>c[k]){canon=false;break;} if(x<c[k])break;} if(!canon)continue;
    int S=c[4]+c[5]+c[6]+c[7],T=c[2]+c[3]+c[6]+c[7],U=c[1]+c[3]+c[5]+c[7]; vector<double> r3(N,0.); f3(r3,c);
    { auto r=r3; f2(r,-1,c[6]+c[7],c[4]+c[5],c[2]+c[3],c[0]+c[1]); f2(r,-1,c[5]+c[7],c[4]+c[6],c[1]+c[3],c[0]+c[2]); f2(r,-1,c[3]+c[7],c[2]+c[6],c[1]+c[5],c[0]+c[4]); pr("C",c,-1,f1(S)+f1(T)+f1(U),r); }
    // two of the cuts equal up to complement?  find a pair with empty "difference"
    int pr2[3][3]={{2,1,0},{2,0,1},{1,0,2}}; // bit positions (a,b), third
    for(auto&z:pr2){ int A=z[0],B=z[1],D=z[2]; int eq=0,ne=0; for(int k=0;k<8;k++){ if(((k>>A)^(k>>B))&1)ne+=c[k]; else eq+=c[k];} if(ne&&eq)continue;
      int d[4]={0,0,0,0}; for(int k=0;k<8;k++)d[2*((k>>A)&1)+((k>>D)&1)]+=c[k]; int s=d[2]+d[3],u=d[1]+d[3];
      for(int k=1;k<=5;k++){ auto r=r3; f2(r,-1,s,0,0,v-s); f2(r,-(2*k+1),d[3],d[2],d[1],d[0]); char b[8]; int cc[8]={d[0],d[1],0,0,0,0,d[2],d[3]}; sprintf(b,"D%d",k); pr(b,cc,-k*(k+1),(2*k+1)*f1(s)+k*(k+1)*f1(u),r);} }
   }}}}
}
