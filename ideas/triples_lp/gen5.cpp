// Rows using Z_A = #{edges containing A} - c_A >= 0, |A|=1 (c = d0 = ceil((v-1)/(n-1))) or |A|=2 (c = 1): valid when every
// pair of vertices is covered.  usage: gen5 n v w
// Z1 x_e x_e' Z_A ; Z2 x_e Z_A (f(S)-1) ; Z3 x_e Z_A Z_A' ; I x_e (N_A-k)(N_A-k-1) ; Z4 Z_A (f(S)-1)(f(T)-1), Z_A (f(S)-k)(f(S)-k-1)
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <string>
using namespace std; typedef array<int,4> Ty; typedef vector<double> V; int n,v,N; double Cb[64][64],F[64];
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
map<Ty,int> id; vector<Ty> ot; Ty can(Ty t){sort(t.begin()+1,t.end());return t;}
int Nv(int i){Ty t={i,0,0,n-i};return id[can(t)];}
// region sizes indexed by mask (bit0=e0,bit1=e1,bit2=e2)
array<int,8> reg(Ty t){array<int,8> r; r[7]=t[0];r[3]=t[1];r[5]=t[2];r[6]=t[3];r[1]=n-t[0]-t[1]-t[2];r[2]=n-t[0]-t[1]-t[3];r[4]=n-t[0]-t[2]-t[3];r[0]=v;for(int i=1;i<8;i++)r[0]-=r[i];return r;}
void pr(string tag,double k0,double k1,V&r){printf("%s %.17g %.17g",tag.c_str(),k0,k1);for(double x:r)printf(" %.17g",x);puts("");}
string J(vector<int>a){string s;for(size_t i=0;i<a.size();i++)s+=(i?",":"")+to_string(a[i]);return s;}
// enumerate ordered placements of k marks into masks with "allowed" predicate, calls g(regions left, ways)
template<class G> void marks(array<int,8> r,int k,const vector<vector<int>>&al,G g,int j=0,double w=1){ if(j==k){g(r,w);return;} for(int m:al[j])if(r[m]>0){auto q=r;q[m]--;marks(q,k,al,g,j+1,w*r[m]);} }
int main(int ac,char**av){ n=atoi(av[1]);v=atoi(av[2]);int w=atoi(av[3]); F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  auto ok=[&](Ty t){int a=t[0],b=t[1],c=t[2],d=t[3];int r1=n-a-b-c,r2=n-a-b-d,r3=n-a-c-d;return min({r1,r2,r3})>=0&&a+b+c+d+r1+r2+r3<=v;};
  for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int d=b;d<=n;d++)for(int e=d;e<=n;e++){Ty t={a,b,d,e};if(ok(t))id[t]=N++;}
  for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int d=0;d<=n;d++)for(int e=0;e<=n;e++){Ty t={a,b,d,e};if(ok(t))ot.push_back(t);}
  int d0=(v-1+n-2)/(n-1); int i0=max(0,2*n-v);
  auto pairs=[&](int i){array<int,4> r={v-2*n+i,n-i,n-i,i};return r;}; // masks bit0 e0, bit1 e1
  // Z1: marks relative to (e0,e2 [the other fixed edge]); e1 contains marks.
  for(int k=1;k<=2;k++){int c=k==1?d0:1; for(int i=i0;i<=n;i++)for(int a=0;a<4;a++)for(int b=(k==2?a:0);b<(k==2?4:1);b++){
     auto rr=pairs(i); double T=rr[a]*(k==2?(rr[b]-(a==b)):1); if(T<=0)continue; V r(N,0.);
     auto mk=[&](int z){return (z&1)|((z&2)<<1);} ; // mask in (e0,e2)
     for(auto t:ot){ if(t[0]+t[2]!=i)continue; vector<vector<int>> al={{mk(a)|2}}; if(k==2)al.push_back({mk(b)|2}); double x=0; marks(reg(t),k,al,[&](array<int,8>,double ww){x+=ww;}); r[id[can(t)]]+=x/T; }
     r[Nv(i)]-=c; pr("Z1:"+J({k,i,a,b}),0,0,r); }}
  // Z2: x_e0, marks A in e1, S for e2.  parameters: k, membership of marks in e0 and S; |S&e0|=p,|S\e0|=q
  for(int k=1;k<=2;k++){int c=k==1?d0:1; for(int m1=0;m1<4;m1++)for(int m2=(k==2?m1:0);m2<(k==2?4:1);m2++){ // bit0 in e0, bit1 in S
     int ine=(m1&1)+(k==2?(m2&1):0),ins=((m1&3)==3)+(k==2?(m2&3)==3:0),outs=((m1&3)==2)+(k==2?(m2&3)==2:0);
     for(int s=max(n,v/2-w);s<=v-max(n,v/2-w);s++)for(int p=0;p<=n;p++){int q=s-p; if(q<0||q>v-n)continue; if(m1<2&&(k==1||m2<2)&&0)continue;
       double T=1; {int e=n,o=v-n; T*=(m1&1)?e--:o--; if(k==2)T*=(m2&1)?e--:o--; T*=C(n-ine,p-ins)*C(v-n-(k-ine),q-outs);} if(T<=0)continue; V r(N,0.);
       for(auto t:ot){ vector<vector<int>> al; int ms[2]={m1,m2}; double x=0; for(int side=0;side<2;side++){ al.clear(); for(int j=0;j<k;j++){int e=ms[j]&1,sg=(ms[j]>>1)&1; vector<int> z={2|e}; if(sg==side)z.push_back(6|e); al.push_back(z);}
            // side=1: e2 inside S; side=0: e2 inside complement
            marks(reg(t),k,al,[&](array<int,8> g,double ww){ int P=side?p-ins:(n-ine)-(p-ins),Q=side?q-outs:(v-n-(k-ine))-(q-outs); int f1=g[5]+g[7],f0=g[4]+g[6]; x+=ww*C(g[1]+g[3],P-f1)*C(g[0]+g[2],Q-f0); }); }
          r[id[can(t)]]+=x/T; }
       for(int i=i0;i<=n;i++){ // - c f(S) : e2 given e0 ; - N_A : e1 given e0
          r[Nv(i)]-=c*(C(p,i)*C(q,n-i)+C(n-p,i)*C(v-n-q,n-i))/(C(n,i)*C(v-n,n-i));
          double y=C(n-ine,i-ine)*C(v-n-(k-ine),n-i-(k-ine))/(C(n,i)*C(v-n,n-i)); r[Nv(i)]-=y; }
       pr("Z2:"+J({k,m1,m2,s,p}),0,c,r); }}}
  // Z3 / I : marks A (in e1), A' (in e2); ka,kb sizes, ov overlap; memberships in e0
  for(int ka=1;ka<=2;ka++)for(int kb=ka;kb<=2;kb++)for(int ov=0;ov<=ka;ov++){ int tot=ka+kb-ov; // marks order: first ka in A; last ov.. of A shared
     if(tot>v)continue; for(int me=0;me<(1<<tot);me++){ int ine=__builtin_popcount(me); if(ine>n||tot-ine>v-n)continue; vector<vector<int>> al; double T=1; {int e=n,o=v-n; for(int j=0;j<tot;j++)T*=(me>>j&1)?e--:o--;}
       int ia=0,ib=0; for(int j=0;j<tot;j++){bool A=j<ka,B=j>=ka-ov; int e=me>>j&1; ia+=A&&e; ib+=B&&e; vector<int> z; for(int u=0;u<4;u++){ if(A&&!(u&1))continue; if(B&&!(u&2))continue; z.push_back(e|(u<<1)); } al.push_back(z);}
       V r3(N,0.); for(auto t:ot){double x=0; marks(reg(t),tot,al,[&](array<int,8>,double ww){x+=ww;}); r3[id[can(t)]]+=x/T;}
       auto lin=[&](V&r,double k,int sz,int in){for(int i=i0;i<=n;i++)r[Nv(i)]+=k*C(n-in,i-in)*C(v-n-(sz-in),n-i-(sz-in))/(C(n,i)*C(v-n,n-i));};
       int ca=ka==1?d0:1,cb=kb==1?d0:1; {V r=r3; lin(r,-cb,ka,ia); lin(r,-ca,kb,ib); if(!(ka==kb&&ov==ka))pr("Z3:"+J({ka,kb,ov,me}),0,ca*cb,r);}
       if(ka==kb&&ov==ka) for(int k=ca;k<=ca+(ka==1?12:6);k++){V r=r3; lin(r,-(2*k+1),ka,ia); pr("ZI:"+J({ka,k,me}),0,k*(k+1),r);} }}
  // Z4: e0 contains A; cuts S (e1), T (e2); cells q[2s+t], marks in cells
  for(int k=1;k<=2;k++){int c=k==1?d0:1; int lo=max(n,v/2-w); for(int q0=0;q0<=v;q0++)for(int q1=0;q0+q1<=v;q1++)for(int q2=0;q0+q1+q2<=v;q2++){int q[4]={q0,q1,q2,v-q0-q1-q2}; int S=q[2]+q[3],U=q[1]+q[3]; if(S<lo||S>v-lo||U<lo||U>v-lo)continue; if(q1<q2)continue; if(S*2>v&&U*2>v)continue;
     for(int m1=0;m1<4;m1++)for(int m2=(k==2?m1:0);m2<(k==2?4:1);m2++){ int g[4]; copy(q,q+4,g); double T=g[m1]--; if(k==2)T*=g[m2]--; if(T<=0||min({g[0],g[1],g[2],g[3]})<0)continue; int R=v-k; T*=F[R]/F[g[0]]/F[g[1]]/F[g[2]]/F[g[3]];
       bool same=(q1==0&&q2==0); if(same&&S*2>v&&0)continue; V r(N,0.); int ms[2]={m1,m2};
       for(auto t:ot){double x=0; for(int s=0;s<2;s++)for(int u=0;u<2;u++){ vector<vector<int>> al; for(int j=0;j<k;j++){vector<int> z; for(int y=0;y<4;y++){ if((y&1)&&(ms[j]>>1)!=s)continue; if((y&2)&&(ms[j]&1)!=u)continue; z.push_back(1|(y<<1)); } al.push_back(z);}
          marks(reg(t),k,al,[&](array<int,8> h,double ww){ // regions in e1&e2 -> cell su; e1 only -> s*, e2 only -> *u ; free -> any
             int gg[4]; copy(g,g+4,gg); gg[2*s+u]-=h[6]+h[7]; if(gg[2*s+u]<0)return; int a1=h[2]+h[3],a2=h[4]+h[5],fr=h[0]+h[1];
             for(int i=0;i<=a1;i++)for(int j=0;j<=a2;j++){int z[4]; copy(gg,gg+4,z); z[2*s+u]-=i+j; z[2*s+1-u]-=a1-i; z[2*(1-s)+u]-=a2-j; if(min({z[0],z[1],z[2],z[3]})<0)continue; x+=ww*C(a1,i)*C(a2,j)*F[fr]/F[z[0]]/F[z[1]]/F[z[2]]/F[z[3]];} }); }
          r[id[can(t)]]+=x/T; }
       // pair terms  N_A f(S), N_A f(T) : e0 contains A, e' mono; and -c f(S)f(T)
       auto naf=[&](double kk,int bit){ int sz[2]={0,0}; for(int z=0;z<4;z++)sz[(z>>bit)&1]+=q[z]; for(int i=i0;i<=n;i++){double x=0; for(int s=0;s<2;s++){ // e'(mask bit1) inside side s ; count over (marks placed in e0, S) for a fixed pair |e0&e'|=i
              auto pp=pairs(i); int R0=pp[0],R1=pp[1],R2=pp[2],R3=pp[3]; // e0 only=R1, e' only=R2
              // marks j on side sj: in e0&e' only if sj==s
              for(int y=0;y<(1<<k);y++){ int r1=R1,r3=R3; double ww=1; bool good=true; int ons=0; for(int j=0;j<k;j++){int sj=(ms[j]>>bit)&1; if(y>>j&1){ if(sj!=s){good=false;break;} ww*=r3--; } else {ww*=r1--; ons+=(sj==s);} } if(!good||ww<=0)continue; 
                 int need=sz[s]-n-ons; x+=ww*C(r1+R0,need); } }
             int nm=0; for(int j=0;j<k;j++)nm+=(ms[j]>>bit)&1; double T2=(k==1?sz[(m1>>bit)&1]:0); T2=1; // number of (marks,S) with this side pattern
             {double Vv=v; T2=Vv*(k==2?v-1:1)*C(v-k,sz[1]-nm);} r[Nv(i)]+=kk*x/T2; } };
       auto ff=[&](V&rr,double kk,const int*cc){for(int i=i0;i<=n;i++){double x=0;for(int a=0;a<2;a++)for(int b=0;b<2;b++){int I=cc[2*a+b],A=cc[2*a+1-b],B=cc[2*(1-a)+b];for(int j=0;j<=n-i;j++)x+=C(I,i)*C(I-i,j)*C(A,n-i-j)*C(I+B-i-j,n-i);} rr[Nv(i)]+=kk*x/(C(v,n)*C(n,i)*C(v-n,n-i));}};
       // normalisation: r above was divided by number of placements with marks pattern given (e0,e1,e2) fixed => T counts ordered marks over fixed cells; convert to prob over all vertex placements
       double all=v*(k==2?v-1.:1.)*F[R]/F[g[0]]/F[g[1]]/F[g[2]]/F[g[3]]; for(double&x:r)x*=T/all;
       auto f1=[&](int s){return (C(s,n)+C(v-s,n))/C(v,n);}; double pA=k==1?double(n)/v:double(n)*(n-1)/v/(v-1);
       if(!same){V sv=r; naf(-1,1); naf(-1,0); ff(r,-c,q); pr("Z4:"+J({k,q[0],q[1],q[2],q[3],m1,m2}),-c,pA+c*(f1(S)+f1(U)),r);}
       else {V sv=r; for(int kk=1;kk<=5;kk++){r=sv; naf(-(2*kk+1),1); ff(r,-c,q); pr("Z5:"+J({k,kk,q[0],q[1],q[2],q[3],m1,m2}),-c*kk*(kk+1),kk*(kk+1)*pA+c*(2*kk+1)*f1(S),r);}} }}}
}
