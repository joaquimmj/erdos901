t=open('pos.cpp').read()
def rp(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
rp("using namespace std;","using namespace std; constexpr int Cb(int n,int k){ return k<0||k>n?0:(k==0||k==n)?1:Cb(n-1,k-1)+Cb(n-1,k);}\n#define UN _Pragma(\"clang loop unroll(full)\")\n")
rp("int S[17][32]; int nc;","int S[17][32]; int cfT[16][32],rh[32]; int nc;")
# fixed-length Horner: dst monomials graded by degree; n = number of remaining variables after substitution
rp("void leaf(int rem){","""template<int n> inline void subst(const int*sr,const ul*p,ul a,ul*q){ // src[5*i+j]
  constexpr int d0=1,d1=d0+Cb(n,1),d2=d1+Cb(n+1,2),d3=d2+Cb(n+2,3),d4=d3+Cb(n+3,4);
  q[0]=(((p[sr[4]]*a+p[sr[3]])*a+p[sr[2]])*a+p[sr[1]])*a+p[sr[0]];
  for(int i=d0;i<d1;i++){const int*z=sr+5*i; q[i]=((p[z[3]]*a+p[z[2]])*a+p[z[1]])*a+p[z[0]];}
  for(int i=d1;i<d2;i++){const int*z=sr+5*i; q[i]=(p[z[2]]*a+p[z[1]])*a+p[z[0]];}
  for(int i=d2;i<d3;i++){const int*z=sr+5*i; q[i]=p[z[1]]*a+p[z[0]];}
  for(int i=d3;i<d4;i++) q[i]=p[sr[5*i]]; }
void leaf(int rem){""")
rp("ul c[5]; const int*sr=L.src.data(); for(int i=0;i<5;i++){ ul t=0; for(int j=L.len[i]-1;j>=0;j--)t=t*a+p[sr[i*5+j]]; c[i]=t; }","ul c[5]; subst<1>(L.src.data(),p,a,c);")
i=t.index("void rec(int l,int rem)"); j=t.index("int main(")
t=t[:i]+"""template<int n> void rec(int rem){ // n variables left
  if constexpr(n==2){leaf(rem);} else {
  int l=nv-n; if(l==4){ if((nodes++)%nparts!=part)return; }
  int v=ord[l],lo,hi; bounds(v,rem,lo,hi); Lv&L=lv[l]; const int*z=cfT[v];
  for(int a=lo;a<=hi;a++){ X[v]=a; int bad=0; int*s0=S[l],*s1=S[l+1]; for(int i=0;i<28;i++){int q=s0[i]+z[i]*a; s1[i]=q; bad|=rh[i]-q;} if(prune_&&bad<0)break; // coefficients are >=0: larger a is bad too
    subst<n-1>(L.src.data(),P[l],a,P[l+1]); rec<n-1>(rem-a);} } }
"""+t[j:]
rp("nc=cf.size();","nc=cf.size(); for(int i=0;i<nc;i++){rh[i]=rhs[i];for(int c=0;c<nv;c++)cfT[c][i]=cf[i][c];}")
rp("gen(gen,0,4); }","gen(gen,0,4); vector<pair<int,vector<int>>> g; for(auto&kv:id[l]){int d=0;for(int x:kv.first)d+=x;g.push_back({d,kv.first});} sort(g.begin(),g.end()); for(size_t i=0;i<g.size();i++)id[l][g[i].second]=i; }")
rp("rec(0,N);","if(nv==16)rec<16>(N); else if(nv==8)rec<8>(N); else abort();")
open('pos.cpp','w').write(t)
