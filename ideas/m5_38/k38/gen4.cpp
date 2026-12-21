// gen4: rows of the LP on 4-tuples of edges.  T[type] = number of ordered 4-tuples (e1..e4) with a given ordered Venn type (15 region sizes).
// A row = sum over nf fixed edges (of a given joint type) of E_{random placement of cells}[ product of 4-nf (or fewer) nonnegative linear forms ] >= 0.
// Linear forms: f(S)-k (f = # monochromatic edges), deg(w)-dmin, codeg(w,w')-1.  Lower order terms use types with repeated edges; constants use T[e,e,e,e]=K.
// usage: gen4 base n v K w dmin out        | gen4 sep n v K w dmin out Tfile nsample seed keep
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <unordered_map>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
#include <thread>
#include <atomic>
#include <random>
using namespace std; typedef array<signed char,16> A; typedef vector<double> V;
int n,v,K,w,dmin_; double Cb[40][40],Fa[40]; struct H{size_t operator()(const A&a)const{size_t h=1469598103934665603ull;for(auto c:a){h^=(unsigned char)c;h*=1099511628211ull;}return h;}};
unordered_map<A,int,H> id; vector<A> can_; int PM[24][16]; struct O{A m;int ix;}; vector<O> OT[5]; // OT[r]: ordered r-types (masks over r bits), index of the 4-type with last edge repeated
A canon(const A&m){A b;bool f=0;for(int p=0;p<24;p++){A c;for(int k=0;k<16;k++)c[PM[p][k]]=m[k];if(!f||c<b){b=c;f=1;}}return b;}
void rec(int k,A&m,array<int,4> r,int un){ if(k==0){for(int j=0;j<4;j++)m[1<<j]=r[j];int u=un;for(int j=0;j<4;j++)u+=r[j];if(u>v)return;m[0]=v-u;A c=canon(m);auto q=id.find(c);int i;if(q==id.end()){i=id.size();id[c]=i;can_.push_back(c);}else i=q->second;OT[4].push_back({m,i});return;}
  if(__builtin_popcount(k)<2){rec(k-1,m,r,un);return;} int mx=n;for(int j=0;j<4;j++)if(k>>j&1)mx=min(mx,r[j]);for(int c=0;c<=mx;c++){auto q=r;for(int j=0;j<4;j++)if(k>>j&1)q[j]-=c;m[k]=c;rec(k-1,m,q,un+c);}m[k]=0;}
struct Fam{int U,M;}; struct LF{vector<pair<double,Fam>> l;double c;}; struct Cfg{int nf,C;int tg[8][6];double tot;}; struct Cand{Cfg g;vector<LF> f;string tag;};
double tab(int R,const int*sz,const int*al,int cN,const int*tg,int c); 
double pick(int R,const int*sz,const int*al,int cN,const int*tg,int c,int r,int need,int*z){ if(r==R){return need?0:tab(R,z,al,cN,tg,c+1);} int mx=(al[r]>>c&1)?min(sz[r],need):0;double s=0;for(int k=0;k<=mx;k++){z[r]=sz[r]-k;double q=pick(R,sz,al,cN,tg,c,r+1,need-k,z);if(q)s+=q*Cb[sz[r]][k];}return s;}
double tab(int R,const int*sz,const int*al,int cN,const int*tg,int c){ if(c==cN-1){double p=1;int t=0;for(int r=0;r<R;r++){if(sz[r]&&!(al[r]>>c&1))return 0;t+=sz[r];}return t==tg[c]?p:0;} int z[16];return pick(R,sz,al,cN,tg,c,0,tg[c],z);}
void fin(Cfg&g){g.tot=1;for(int s=0;s<(1<<g.nf);s++){int m=0;for(int c=0;c<g.C;c++)m+=g.tg[s][c];g.tot*=Fa[m];for(int c=0;c<g.C;c++)g.tot/=Fa[g.tg[s][c]];}}
double cnt(const Cfg&g,const A&m,int fr,const Fam*F){int nf=g.nf,all=(1<<g.C)-1;double r=1;for(int s=0;s<(1<<nf);s++){int sz[16],al[16],R=0,sum=0,tt=0;for(int c=0;c<g.C;c++)tt+=g.tg[s][c];for(int h=0;h<(1<<fr);h++)sum+=m[s|(h<<nf)];if(sum!=tt)return 0;
    for(int h=0;h<(1<<fr);h++){int z=m[s|(h<<nf)];if(!z)continue;int a=all;for(int j=0;j<fr;j++)a&=(h>>j&1)?F[j].U:(all&~F[j].M);if(!a)return 0;sz[R]=z;al[R++]=a;} double q=R?tab(R,sz,al,g.C,g.tg[s],0):1;if(q==0)return 0;r*=q;}return r;}
const double*TT=nullptr;double thr=0; // screening: skip rare 4-types (their terms are >=0, so the screened value is a lower bound)
V row(const Cand&c,bool scr=false){V r(can_.size(),0.);int nf=c.g.nf,F=c.f.size();for(int sub=0;sub<(1<<F);sub++){vector<const LF*> L;double co=1;for(int j=0;j<F;j++)if(sub>>j&1)L.push_back(&c.f[j]);else co*=c.f[j].c;if(co==0)continue;int u=L.size();
    if(nf+u==0){A e{};e[15]=n;e[0]=v-n;r[id[canon(e)]]+=co/K;continue;}
    for(auto&o:OT[nf+u]){if(scr&&nf+u==4&&TT[o.ix]<thr)continue;double x=0;if(u==0)x=cnt(c.g,o.m,0,nullptr);else{ // sides must match before the expensive part
        bool ok=true;for(int s=0;s<(1<<nf)&&ok;s++){int a=0,b=0;for(int h=0;h<(1<<u);h++)a+=o.m[s|(h<<nf)];for(int q=0;q<c.g.C;q++)b+=c.g.tg[s][q];ok=a==b;}if(!ok)continue;
        int ix[4]={0,0,0,0};Fam Fm[4];while(true){double cc=1;for(int j=0;j<u;j++){Fm[j]=L[j]->l[ix[j]].second;cc*=L[j]->l[ix[j]].first;}x+=cc*cnt(c.g,o.m,u,Fm);int j=0;while(j<u&&++ix[j]==(int)L[j]->l.size())ix[j++]=0;if(j==u)break;}}
      if(x)r[o.ix]+=co*x/c.g.tot;}}return r;}
V rowS(const Cand&c){return row(c,true);}
LF mono(int S,int all,int k){return LF{{{1.,{S,0}},{1.,{all&~S,0}}},-(double)k};} LF has(int M,int all,int k){return LF{{{1.,{all,M}}},-(double)k};}
string J(const vector<int>&a){string s;for(size_t i=0;i<a.size();i++)s+=(i?",":"")+to_string(a[i]);return s;}
vector<A> trip; // canonical types of nf edges, as region sizes over nf bits
vector<A> fixedTypes(int nf){vector<A> R;map<vector<int>,int> seen;for(auto&o:OT[nf]){int p[4]={0,1,2,3};vector<int> b;do{bool good=true;for(int j=nf;j<4;j++)good&=p[j]==j;if(!good)continue;vector<int> c(1<<nf);for(int k=0;k<(1<<nf);k++){int r=0;for(int j=0;j<nf;j++)if(k>>j&1)r|=1<<p[j];c[r]=o.m[k];}if(b.empty()||c<b)b=c;}while(next_permutation(p,p+4));if(!seen.count(b)){seen[b]=1;A m{};for(int k=0;k<(1<<nf);k++)m[k]=b[k];R.push_back(m);}}return R;}
int main(int ac,char**av){bool sep=!strcmp(av[1],"sep");n=atoi(av[2]);v=atoi(av[3]);K=atoi(av[4]);w=atoi(av[5]);dmin_=atoi(av[6]);string fn=av[7];
  Fa[0]=1;for(int i=1;i<40;i++)Fa[i]=Fa[i-1]*i;for(int i=0;i<40;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;{int p[4]={0,1,2,3},q=0;do{for(int k=0;k<16;k++){int r=0;for(int j=0;j<4;j++)if(k>>j&1)r|=1<<p[j];PM[q][k]=r;}q++;}while(next_permutation(p,p+4));}
  A m{};rec(15,m,{n,n,n,n},0); for(int r=1;r<4;r++)for(auto&o:OT[4]){bool ok=true;for(int k=1;k<16&&ok;k++)if(o.m[k]){int h=k>>(r-1);ok=(h==0||h==(1<<(5-r))-1);}if(!ok)continue;A q{};for(int k=0;k<16;k++)if(o.m[k]){int lo=k&((1<<(r-1))-1);q[lo|((k>>(r-1))?1<<(r-1):0)]=o.m[k];}OT[r].push_back({q,o.ix});}
  vector<Cand> L; int s0=(v+1)/2;
  if(!sep){FILE*ty=fopen((fn+".ty").c_str(),"w");for(auto&t:can_){for(int k=0;k<16;k++)fprintf(ty,"%d ",t[k]);fputs("\n",ty);}fclose(ty);FILE*of=fopen((fn+".ot").c_str(),"wb");for(int r=1;r<=4;r++)for(auto&o:OT[r]){int z[18];z[0]=r;for(int k=0;k<16;k++)z[1+k]=o.m[k];z[17]=o.ix;fwrite(z,4,18,of);}fclose(of);
    auto cuts=[&](const A&m,int nf,auto cb){int R=1<<nf;vector<int> c(R,0);while(true){int s=0;for(int x:c)s+=x;if(s>=s0&&s<=s0+w)cb(c);int j=0;while(j<R&&++c[j]>m[j])c[j++]=0;if(j==R)break;}};
    for(int nf=1;nf<=3;nf++)for(auto&m:fixedTypes(nf)){int R=1<<nf;vector<int> mm(m.begin(),m.begin()+R);
      cuts(m,nf,[&](const vector<int>&c){Cfg g;g.nf=nf;g.C=2;for(int s=0;s<R;s++){g.tg[s][1]=c[s];g.tg[s][0]=m[s]-c[s];}fin(g);string t=J(mm)+"|"+J(c);
        if(nf==3)L.push_back({g,{mono(2,3,1)},"P:"+t}); if(nf==2)for(int k=1;k<=5;k++)L.push_back({g,{mono(2,3,k),mono(2,3,k+1)},"I"+to_string(k)+":"+t}); if(nf==1)for(int k=1;k<=5;k++)L.push_back({g,{mono(2,3,1),mono(2,3,k),mono(2,3,k+1)},"T"+to_string(k)+":"+t});});
      // marks (at most 2) with 4-nf forms: nf=3 single form; nf=2 squares
      for(int a=0;a<R;a++){if(!m[a])continue;Cfg g;g.nf=nf;g.C=2;for(int s=0;s<R;s++){g.tg[s][1]=s==a;g.tg[s][0]=m[s]-(s==a);}fin(g);string t=J(mm)+"|"+to_string(a);if(nf==3)L.push_back({g,{has(2,3,dmin_)},"D:"+t});if(nf==2)for(int k=dmin_;k<dmin_+9;k++)L.push_back({g,{has(2,3,k),has(2,3,k+1)},"DD"+to_string(k)+":"+t});
        if(nf>=2)for(int b=a;b<R;b++){if(m[b]-(a==b)<=0)continue;Cfg h;h.nf=nf;h.C=3;for(int s=0;s<R;s++){h.tg[s][1]=s==a;h.tg[s][2]=s==b;h.tg[s][0]=m[s]-(s==a)-(s==b);}fin(h);string u=t+","+to_string(b);if(nf==3)L.push_back({h,{has(6,7,1)},"C:"+u});else for(int k=1;k<4;k++)L.push_back({h,{has(6,7,k),has(6,7,k+1)},"CC"+to_string(k)+":"+u});}}}
    for(int s=s0;s<=s0+w;s++)for(int k=1;k<=5;k++)for(int l=k;l<=5;l++){Cfg g;g.nf=0;g.C=2;g.tg[0][1]=s;g.tg[0][0]=v-s;fin(g);L.push_back({g,{mono(2,3,k),mono(2,3,k+1),mono(2,3,l),mono(2,3,l+1)},"F:"+J({s,k,l})});}
  }else{ // random candidates: products of cut forms and mark forms with 0..3 fixed edges
    int ns=atoi(av[9]);mt19937_64 g(atoi(av[10]));vector<A> ft[4];for(int nf=1;nf<=3;nf++)ft[nf]=fixedTypes(nf);auto U=[&](int k){return (int)(g()%k);};
    while((int)L.size()<ns){int nf=1+(U(5)>0)+(U(5)>3);if(U(12)==0)nf=0;if(getenv("NF"))nf=getenv("NF")[U(strlen(getenv("NF")))]-48;int fr=4-nf;A m{};if(nf)m=ft[nf][U(ft[nf].size())];else m[0]=v; int nc=1+U(min(fr,2)),nm=U(3);if(nf==3)nc=U(2),nm=nc?0:1+U(2);vector<int> cell(v),side(v);int p=0;for(int s=0;s<(1<<nf);s++)for(int j=0;j<m[s];j++)side[p++]=s;
      vector<int> pr(v);for(int i=0;i<v;i++)pr[i]=i;shuffle(pr.begin(),pr.end(),g);int B=1<<nc;vector<int> S(v,0);for(int c=0;c<nc;c++){int z=s0-U(2)+U(w+1);if(c&&U(3)==0){int flips=1+U(3);for(int i=0;i<v;i++)if(S[i]&1)S[i]|=2;for(int q=0;q<flips;q++)S[U(v)]^=2;}else{shuffle(pr.begin(),pr.end(),g);for(int i=0;i<z;i++)S[pr[i]]|=1<<c;}}
      if(B+nm>6)nm=6-B;for(int i=0;i<v;i++)cell[i]=S[i];vector<int> mk;for(int q=0;q<nm;q++){int x;do x=U(v);while(find(mk.begin(),mk.end(),x)!=mk.end());mk.push_back(x);cell[x]=B+q;}
      Cfg c;c.nf=nf;c.C=B+nm;memset(c.tg,0,sizeof c.tg);for(int i=0;i<v;i++)c.tg[side[i]][cell[i]]++;fin(c);int all=(1<<c.C)-1;vector<LF> f;string t;auto cut=[&](int j,int k){int M=0;for(int q=0;q<B;q++)if(q>>j&1)M|=1<<q;for(int q=0;q<nm;q++)if(S[mk[q]]>>j&1)M|=1<<(B+q);t+=" cut"+to_string(M)+"-"+to_string(k);return mono(M,all,k);};
      auto mark=[&](int M,int k){t+=" has"+to_string(M)+"-"+to_string(k);return has(M,all,k);};
      while((int)f.size()<fr){int left=fr-f.size();int ty=U(4);if(ty==0){f.push_back(cut(U(nc?nc:1),1));}else if(ty==1&&left>=2){int j=U(nc?nc:1),k=1+U(4);f.push_back(cut(j,k));f.push_back(cut(j,k+1));}else if(ty==2&&nm>=1){f.push_back(mark(1<<(B+U(nm)),dmin_));}else if(ty==3&&nm==2){f.push_back(mark(3<<B,1));}if(nc==0&&nm==0)break;}
      if((int)f.size()<1)continue;string tg="R:"+to_string(nf)+"|"+to_string(c.C);for(int s=0;s<(1<<nf);s++){tg+="|";for(int q=0;q<c.C;q++)tg+=(q?",":"")+to_string(c.tg[s][q]);}L.push_back({c,f,tg+t});}
  }
  int N=can_.size(),Q=L.size(); int nt=atoi(getenv("NT")?getenv("NT"):"8"); atomic<int> nx{0}; FILE*o=fopen((fn+".bin").c_str(),"wb"),*tg=fopen((fn+".tag").c_str(),"w");
  if(!sep){vector<V> R(Q);vector<thread> th;for(int t=0;t<nt;t++)th.emplace_back([&]{int i;while((i=nx++)<Q)R[i]=row(L[i]);});for(auto&t:th)t.join();for(int i=0;i<Q;i++){fwrite(R[i].data(),8,N,o);fprintf(tg,"%s\n",L[i].tag.c_str());}printf("%d types %d rows\n",N,Q);}
  else{V T(N);FILE*f=fopen(av[8],"rb");if(fread(T.data(),8,N,f)!=(size_t)N)return 1;fclose(f);int keep=atoi(av[11]);{vector<double> mu(N,0.);for(auto&o:OT[4])mu[o.ix]+=T[o.ix];vector<int> q(N);for(int j=0;j<N;j++)q[j]=j;sort(q.begin(),q.end(),[&](int x,int y){return T[x]<T[y];});double tot=0,cu=0;for(double x:mu)tot+=x;double fr=getenv("SCR")?atof(getenv("SCR")):0;for(int j:q){cu+=mu[j];thr=T[j];if(cu>fr*tot)break;}if(!getenv("SCR"))thr=-1e300;TT=T.data();int sk=0;for(int j=0;j<N;j++)sk+=T[j]<thr;printf("screen skips %d of %d orbits\n",sk,N);}vector<pair<double,int>> val(Q);vector<V> R(Q);vector<thread> th;for(int t=0;t<nt;t++)th.emplace_back([&]{int i;while((i=nx++)<Q){double s=0,a=0;V r;if(L[i].g.nf<3){r=rowS(L[i]);for(int j=0;j<N;j++){s+=r[j]*T[j];a=max(a,fabs(r[j])*(fabs(T[j])+1));}if(!(s<-1e-7*a)){val[i]={a>0?s/a:0,i};continue;}}r=row(L[i]);s=a=0;for(int j=0;j<N;j++){s+=r[j]*T[j];a=max(a,fabs(r[j])*(fabs(T[j])+1));}val[i]={a>0?s/a:0,i};if(s<-1e-7*a)R[i]=r;}});for(auto&t:th)t.join();sort(val.begin(),val.end());int k=0;for(auto&p:val){if(k>=keep||p.first>=-1e-7)break;fwrite(R[p.second].data(),8,N,o);fprintf(tg,"%s\n",L[p.second].tag.c_str());k++;}printf("%d violated kept, worst %.3e\n",k,val[0].first);}
  fclose(o);fclose(tg);}
