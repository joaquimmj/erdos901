// loc blocks from the definition: for every edge E and EVERY set S with |S|=s, |S n E|=e: weight(S) * sum_{J,L} Z[occ J, occ L] prod_{q in R} <centred J, centred L>_q
#include <cstdio>
#include <vector>
#include <map>
#include <array>
#include <cmath>
using namespace std; typedef unsigned U;
struct Job{int R,mode;vector<double> Z;};
int main(){int v,K,dm;scanf("%d%d%d",&v,&K,&dm);vector<U>H(K);for(auto&h:H){h=0;for(int i=0,x;i<5;i++){scanf("%d",&x);h|=1u<<x;}}
 int n;scanf("%d",&n);map<pair<int,int>,vector<Job>>J;map<int,int>id;vector<array<int,5>>hd(n);vector<vector<array<double,3>>>zz(n);
 auto num=[&](int k){auto it=id.find(k);return it!=id.end()?it->second:id.emplace(k,(int)id.size()).first->second;};
 for(int a=0;a<6;a++)for(int b=0;a+b<6;b++)for(int c=0;a+b+c<6;c++)num(a+6*b+36*c+216*(5-a-b-c));
 int M=id.size();
 for(int j=0;j<n;j++){int s,e,R,m,c;scanf("%d%d%d%d%d",&s,&e,&R,&m,&c);Job q{R,m,vector<double>(M*M,0.)};while(c--){int a,b;double z;scanf("%d%d%lf",&a,&b,&z);if(id.count(a)&&id.count(b))q.Z[id[a]*M+id[b]]=z;}J[{s,e+10*m}].push_back(q);}
 double tot[2]={0,0};vector<int>k(K);
 auto P=[](U x){return __builtin_popcount(x);};
 map<int,int>sizes;for(auto&x:J)sizes[x.first.first]=1;
 for(auto&sz:sizes){int s=sz.first;for(U S=(1u<<s)-1;S<(1u<<v);){
   int f=0,g=0;for(U h:H){f+=((h&S)==h)||!(h&S);g+=(S&h)==S;}
   for(U E:H){int e=P(E&S);for(int mode=0;mode<2;mode++){auto it=J.find({s,e+10*mode});if(it==J.end())continue;
     double w=mode?g-(s==1?dm:1):f-1;if(w==0)continue;
     double cnt=1;for(int i=0;i<e;i++)cnt*=(5.-i)/(i+1);for(int i=0;i<s-e;i++)cnt*=(v-5.-i)/(i+1);w/=cnt;
     U all=(v==32?~0u:(1u<<v)-1),c[4]={all&~E&~S,E&~S,S&~E,E&S};int d[4];for(int q=0;q<4;q++)d[q]=P(c[q]);
     vector<array<int,4>>x(K);for(int a=0;a<K;a++){int t=0,b=1;for(int q=0;q<4;q++){x[a][q]=P(H[a]&c[q]);t+=b*x[a][q];b*=6;}k[a]=id[t];}
     double sum=0;for(int a=0;a<K;a++)for(int b=0;b<K;b++){double g4[4];for(int q=0;q<4;q++)g4[q]=d[q]?P(H[a]&H[b]&c[q])-double(x[a][q]*x[b][q])/d[q]:0;
       double pr[16];pr[0]=1;for(int R=1;R<16;R++){int q=__builtin_ctz(R);pr[R]=pr[R&(R-1)]*g4[q];}
       for(auto&j:it->second)sum+=j.Z[k[a]*M+k[b]]*pr[j.R];}
     tot[mode]+=w*sum;}}
   U t=S&-S,r=S+t;S=(((r^S)>>2)/t)|r;}}
 printf("%.17g %.17g\n",tot[0],tot[1]);}
