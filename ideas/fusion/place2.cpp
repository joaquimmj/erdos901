// Placement probabilities for ordered edge triples, with the root x at ANY fixed position.  (Extension of ../local_ineq/place.cpp.)
// The v vertices are ordered; x has a fixed position, the W = v-1 others are in uniformly random order.  A query has k special
// positions s_0<..<s_{k-1} hence k+1 zones.  x lies either in zone rz (rs = -1) or AT the special position rs.
// cap_z = number of positions of zone z available to the non-root vertices.  For each of the three edges: must / mustnot = bit sets of
// special positions, zm = bit set of allowed zones for all other vertices of the edge (x included when it lies in a zone).
// Output for every oriented type t = (m;|123|,|12|,|13|,|23|) (regions without x): probability that a fixed triple satisfies the query.
// stdin : n W NT, NT lines "m a b c d", NQ, NQ lines "k rs rz cap_0..cap_k (must mustnot zm) x 3";  stdout: NQ*NT doubles.
#include <cstdio>
#include <vector>
#include <map>
#include <array>
#include <cmath>
#include <functional>
using namespace std;
typedef array<int,4> Cap; double Cb[64][64];
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
int n,W; struct Q{int k,rs,rz; int cap[4],must[3],mnot[3],zm[3];};
double ways(const int*reg0,const int*mb,const Q&q){
  for(int j=0;j<3;j++){
    if(q.rs>=0){ if((q.must[j]>>q.rs&1)&&!mb[j]) return 0; if((q.mnot[j]>>q.rs&1)&&mb[j]) return 0; }
    else if(mb[j]&&!(q.zm[j]>>q.rz&1)) return 0; }
  double tot=0; vector<int> sp; for(int s=0;s<q.k;s++) if(s!=q.rs) sp.push_back(s);
  int nr=1; for(size_t s=0;s<sp.size();s++) nr*=8;
  for(int code=0;code<nr;code++){
    int reg[8]; for(int r=0;r<8;r++)reg[r]=reg0[r]; int c=code; bool ok=true;
    for(size_t u=0;u<sp.size()&&ok;u++){ int s=sp[u],r=c%8; c/=8;
      for(int j=0;j<3;j++){ int bit=r>>(2-j)&1; if((q.must[j]>>s&1)&&!bit) ok=false; if((q.mnot[j]>>s&1)&&bit) ok=false; }
      if(ok&&--reg[r]<0) ok=false; }
    if(!ok) continue;
    map<Cap,double> st; Cap c0={0,0,0,0}; for(int z=0;z<=q.k;z++)c0[z]=q.cap[z]; st[c0]=1;
    for(int r=1;r<8&&!st.empty();r++){ int u=reg[r]; if(!u) continue; int al=(1<<(q.k+1))-1; for(int j=0;j<3;j++) if(r>>(2-j)&1) al&=q.zm[j];
      vector<int> zs; for(int z=0;z<=q.k;z++) if(al>>z&1) zs.push_back(z);
      map<Cap,double> ns; if(zs.empty()){ st.clear(); break; }
      for(auto&p:st){
        function<void(int,int,Cap,double)> rec=[&](int idx,int left,Cap cp,double w){
          int z=zs[idx]; if(idx==(int)zs.size()-1){ if(left>cp[z]) return; w*=C(cp[z],left); cp[z]-=left; if(w) ns[cp]+=w; return; }
          for(int x=0;x<=left&&x<=cp[z];x++){ Cap c2=cp; c2[z]-=x; rec(idx+1,left-x,c2,w*C(cp[z],x)); } };
        rec(0,u,p.first,p.second); }
      st.swap(ns); }
    for(auto&p:st){ int rem=0; for(int z=0;z<=q.k;z++) rem+=p.first[z]; if(rem==reg[0]) tot+=p.second; }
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
  for(int qi=0;qi<NQ;qi++){ Q q; if(scanf("%d %d %d",&q.k,&q.rs,&q.rz)!=3) return 1; for(int z=0;z<=q.k;z++) if(scanf("%d",&q.cap[z])!=1) return 1;
    for(int j=0;j<3;j++) if(scanf("%d %d %d",&q.must[j],&q.mnot[j],&q.zm[j])!=3) return 1;
    for(int t=0;t<NT;t++) row[t]=ways(regs[t].data(),mbs[t].data(),q)/tot[t];
    fwrite(row.data(),8,NT,stdout); }
  return 0;
}
