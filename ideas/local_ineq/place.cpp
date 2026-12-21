// Placement probabilities for ordered edge triples.  The W non-root vertices are put in a uniformly random order.
// A query fixes k special positions (k <= 3), i.e. k+1 zones with given capacities (sum = W - k), and for each of the
// three edges: which special positions it must / must not contain, which zones its other vertices may use, and
// whether it may contain the root.  For every oriented triple type t = (m; |123|, |12|, |13|, |23|) the output is
//      P[ a fixed triple of exact type t satisfies the query ]  = (#region labellings of the positions) / multinomial.
// stdin : n W NT, NT lines "m a b c d", NQ, NQ lines "k nzones cap_0..  (must mustnot zmask rootok) x 3"
// rootok: 0 the edge avoids the root, 1 may contain it, 2 must contain it
// stdout: NQ*NT doubles (binary, row = query)
#include <cstdio>
#include <vector>
#include <map>
#include <array>
#include <cmath>
#include <functional>
using namespace std;
typedef array<int,8> Cap;
double Cb[64][64];
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
int n,W;
struct Q{int k,nzn; int cap[8]; int must[3],mnot[3],zm[3],rok[3];};
double ways(const int*reg0,const int*mb,const Q&q){
  for(int j=0;j<3;j++){ if(mb[j]&&!q.rok[j]) return 0; if(!mb[j]&&q.rok[j]==2) return 0; }
  double tot=0; int nr=1; for(int s=0;s<q.k;s++) nr*=8;
  for(int code=0;code<nr;code++){
    int reg[8]; for(int r=0;r<8;r++)reg[r]=reg0[r]; int c=code; bool ok=true;
    for(int s=0;s<q.k&&ok;s++){ int r=c%8; c/=8;
      for(int j=0;j<3;j++){ int bit=r>>(2-j)&1; if((q.must[j]>>s&1)&&!bit) ok=false; if((q.mnot[j]>>s&1)&&bit) ok=false; }
      if(ok){ reg[r]--; if(reg[r]<0) ok=false; } }
    if(!ok) continue;
    map<Cap,double> st; Cap c0; c0.fill(0); for(int z=0;z<q.nzn;z++)c0[z]=q.cap[z]; st[c0]=1;
    for(int r=1;r<8&&!st.empty();r++){ int u=reg[r]; if(!u) continue; int al=255; for(int j=0;j<3;j++) if(r>>(2-j)&1) al&=q.zm[j]; al&=(1<<q.nzn)-1;
      vector<int> zs; for(int z=0;z<q.nzn;z++) if(al>>z&1) zs.push_back(z);
      map<Cap,double> ns; if(zs.empty()){ st.clear(); break; }
      for(auto&p:st){ // distribute u vertices into zones zs
        vector<int> cnt(zs.size(),0);
        function<void(int,int,Cap,double)> rec=[&](int idx,int left,Cap cp,double w){
          if(idx==(int)zs.size()-1){ int z=zs[idx]; if(left>cp[z]) return; double ww=w*C(cp[z],left); cp[z]-=left; if(ww) ns[cp]+=ww; return; }
          int z=zs[idx]; for(int x=0;x<=left&&x<=cp[z];x++){ Cap c2=cp; c2[z]-=x; rec(idx+1,left-x,c2,w*C(cp[z],x)); } };
        rec(0,u,p.first,p.second); }
      st.swap(ns); }
    for(auto&p:st){ int rem=0; for(int z=0;z<q.nzn;z++) rem+=p.first[z]; if(rem==reg[0]) tot+=p.second; }
  }
  return tot;
}
int main(){
  for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=(j==0||j==i)?1:Cb[i-1][j-1]+Cb[i-1][j];
  int NT; if(scanf("%d %d %d",&n,&W,&NT)!=3) return 1; vector<array<int,8>> regs(NT); vector<array<int,3>> mbs(NT); vector<double> tot(NT);
  double lf[64]; lf[0]=0; for(int i=1;i<64;i++) lf[i]=lf[i-1]+log((double)i);
  for(int t=0;t<NT;t++){ int m,a,b,c,d; if(scanf("%d %d %d %d %d",&m,&a,&b,&c,&d)!=5) return 1; int mb[3]={m>>2&1,m>>1&1,m&1};
    array<int,8> r; r[7]=a; r[6]=b; r[5]=c; r[3]=d; r[4]=n-mb[0]-a-b-c; r[2]=n-mb[1]-a-b-d; r[1]=n-mb[2]-a-c-d; r[0]=W-r[1]-r[2]-r[3]-r[4]-r[5]-r[6]-r[7];
    regs[t]=r; mbs[t]={mb[0],mb[1],mb[2]}; double lt=lf[W]; for(int k=0;k<8;k++) lt-=lf[r[k]]; tot[t]=exp(lt); }
  int NQ; if(scanf("%d",&NQ)!=1) return 1; vector<double> row(NT);
  for(int qi=0;qi<NQ;qi++){ Q q; if(scanf("%d %d",&q.k,&q.nzn)!=2) return 1; for(int z=0;z<q.nzn;z++) if(scanf("%d",&q.cap[z])!=1) return 1;
    for(int j=0;j<3;j++) if(scanf("%d %d %d %d",&q.must[j],&q.mnot[j],&q.zm[j],&q.rok[j])!=4) return 1;
    for(int t=0;t<NT;t++){ bool bad=false; for(int k=0;k<8;k++) if(regs[t][k]<0) bad=true; row[t]=bad?0:ways(regs[t].data(),mbs[t].data(),q)/tot[t]; }
    fwrite(row.data(),8,NT,stdout); }
  return 0;
}
