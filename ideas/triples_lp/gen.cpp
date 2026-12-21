// Rows of the symmetrised "triples of edges" LP for m(n,v).  See README.md.
// Variables: T[type] = number of ordered triples (e1,e2,e3) of edges with given Venn type
//   type = (n123, n12, n13, n23) (n12 = |e1&e2 \ e3| ...).  Pairs and singles are the types with e3=e2, etc.
// usage: gen n v smin  -> prints nvars, types, then rows  "tag  const_K  coef..." meaning
//   const_K*K + sum coef*T >= 0, where T(e1,e2,e3)= ordered triple counts.
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
using namespace std; typedef long double D; typedef array<int,4> Ty;
int n,v; double Cb[64][64], F[64];
double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
map<Ty,int> id; vector<Ty> ty;
Ty canon(Ty t){ // permute edges: swaps n12,n13,n23
  sort(t.begin()+1,t.end()); return t;}
bool ok(Ty t){int a=t[0],b=t[1],c=t[2],d=t[3]; if(min({a,b,c,d})<0)return 0; int r1=n-a-b-c,r2=n-a-b-d,r3=n-a-c-d;
  if(min({r1,r2,r3})<0)return 0; return a+b+c+d+r1+r2+r3<=v;}
double mult(int m,int a,int b,int c,int d){ if(min({a,b,c,d})<0||a+b+c+d!=m)return 0; return F[m]/F[a]/F[b]/F[c]/F[d];}
// ways to put regions into classes (s,t) with counts p[2s+t]: a fixed at (S,Tt); b has s=S; c has t=Tt; d free
double W(int S,int Tt,int a,int b,int c,int d,array<int,4> p){ double r=0; p[2*S+Tt]-=a; if(p[2*S+Tt]<0)return 0;
  for(int k=0;k<=b;k++)for(int l=0;l<=c;l++){ auto q=p; q[2*S+0]-=k; q[2*S+1]-=b-k; q[Tt]-=l; q[2+Tt]-=c-l;
    if(min({q[0],q[1],q[2],q[3]})<0)continue; r+=C(b,k)*C(c,l)*mult(d,q[0],q[1],q[2],q[3]); } return r;}
int main(int c,char**av){ n=atoi(av[1]);v=atoi(av[2]);int smin=atoi(av[3]);
  F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int d=b;d<=n;d++)for(int e=d;e<=n;e++){Ty t={a,b,d,e}; if(ok(t)){id[t]=ty.size();ty.push_back(t);}}
  int N=ty.size(); printf("%d\n",N); for(auto&t:ty)printf("%d %d %d %d\n",t[0],t[1],t[2],t[3]);
  // ordered types list
  vector<Ty> ot; for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int d=0;d<=n;d++)for(int e=0;e<=n;e++){Ty t={a,b,d,e};if(ok(t))ot.push_back(t);}
  // T(ordered type) with t = number of ordered triples of that exact ordered type.
  auto idx=[&](Ty t){return id[canon(t)];};
  auto pr=[&](const char*tag,double k,vector<double>&r){ double m=fabs(k); for(double x:r)m=max(m,fabs(x)); if(m==0)return; printf("%s %.17g",tag,k); for(double x:r)printf(" %.17g",x); puts("");};
  // pair variable N_i (ordered pairs (e1,e2) with |e1&e2|=i) = T of ordered type e3=e2: n123=i,n12=0,n13=0,n23=n-i
  auto Nv=[&](int i){return i==n? idx({n,0,0,0}):idx({i,0,0,n-i});};
  // family P: x_e x_e' (f(S)-1) >= 0 : e1,e2 fixed with |e1&e2|=i, S has a in both, b in e1 only, c in e2 only, d outside
  for(int i=max(0,2*n-v);i<=n;i++)for(int s=smin;s<=v-smin;s++)for(int a=0;a<=i;a++)for(int b=0;b<=n-i;b++)for(int g=0;g<=n-i;g++){
    int o=v-2*n+i, d=s-a-b-g; if(d<0||d>o)continue; vector<double> r(N,0.); double tot=C(i,a)*C(n-i,b)*C(n-i,g)*C(o,d);
    for(auto&t:ot){ if(t[0]+t[1]!=i)continue; int n3=n-t[0]-t[2]-t[3];
      double w=C(i-t[0],a-t[0])*C(n-i-t[2],b-t[2])*C(n-i-t[3],g-t[3])*C(o-n3,d-n3)+C(i-t[0],a)*C(n-i-t[2],b)*C(n-i-t[3],g)*C(o-n3,d);
      r[idx(t)]+=w/tot; }
    r[Nv(i)]-=1; char b1[64]; sprintf(b1,"P:%d,%d,%d,%d,%d",i,s,a,b,g); pr(b1,0,r); }
  // family Q: x_e (f(S)-1)(f(T)-1) >= 0, 4 classes; and integer versions for S=T
  for(int q0=0;q0<=v;q0++)for(int q1=0;q0+q1<=v;q1++)for(int q2=0;q0+q1+q2<=v;q2++){ int q3=v-q0-q1-q2; int s=q2+q3,u=q1+q3;
    if(s<smin||s>v-smin||u<smin||u>v-smin)continue; 
    if(2*s>v||2*u>v)continue;               // complement symmetry of S and of T
    if(q1<q2)continue;                      // S<->T
    for(int p0=0;p0<=min(n,q0);p0++)for(int p1=0;p0+p1<=n&&p1<=q1;p1++)for(int p2=0;p0+p1+p2<=n&&p2<=q2;p2++){int p3=n-p0-p1-p2; if(p3>q3)continue;
      array<int,4>p={p0,p1,p2,p3},q={q0-p0,q1-p1,q2-p2,q3-p3}; double tot=mult(n,p0,p1,p2,p3)*mult(v-n,q[0],q[1],q[2],q[3]);
      vector<double> r(N,0.);
      for(auto&t:ot){ int r1=n-t[0]-t[1]-t[2],r2=n-t[0]-t[1]-t[3],r3=n-t[0]-t[2]-t[3],r0=v-t[0]-t[1]-t[2]-t[3]-r1-r2-r3; double w=0;
        for(int S=0;S<2;S++)for(int Q=0;Q<2;Q++){ double x=W(S,Q,t[0],t[1],t[2],r1,p); if(x) w+=x*W(S,Q,t[3],r2,r3,r0,q);} r[idx(t)]+=w/tot; }
      // - f(S) - f(T): pairs (e1,e2)
      auto one=[&](int k){double z=0; int A=k?p2+p3:p1+p3; (void)A; return z;}; (void)one;
      vector<double> lin(N,0.);
      for(int i=max(0,2*n-v);i<=n;i++){ int ss=p2+p3,uu=p1+p3; auto g=[&](int inS,int size){ int os=size-inS; // e1 has inS in S
            return (C(inS,i)*C(os,n-i)+C(n-inS,i)*C(v-n-os,n-i))/(C(n,i)*C(v-n,n-i)); };
        lin[Nv(i)]-=g(ss,s)+g(uu,u); }
      bool same=(q1==0&&q2==0);
      if(!same){ auto x=r; for(int j=0;j<N;j++)x[j]+=lin[j]; char b[96]; sprintf(b,"Q:%d,%d,%d,%d,%d,%d,%d,%d",p[0],p[1],p[2],p[3],q0,q1,q2,q3); pr(b,1,x);}
      else for(int k=1;k<=6;k++){ auto x=r; for(int j=0;j<N;j++)x[j]+=lin[j]/2*(2*k+1); char b[96]; sprintf(b,"I%d:%d,%d,%d,%d,%d,%d,%d,%d",k,p[0],p[1],p[2],p[3],q0,q1,q2,q3); pr(b,k*(k+1),x);} // (f-k)(f-k-1)
    }}
}
