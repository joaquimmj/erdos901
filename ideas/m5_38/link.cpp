// link d L cap samples : links of a vertex of degree d on L labels, multiplicities as equal as possible (all >=1).
// exact P = Int_0^1 Pr(some row all early and some row all late) dx by inclusion-exclusion; prints min/mean/max and s = sum C(mult,2)
#include <bits/stdc++.h>
using namespace std; typedef unsigned U; double be[70][70];
double P(const vector<U>&r){int d=r.size(); vector<U> un(1<<d,0); for(int m=1;m<1<<d;m++)un[m]=un[m&(m-1)]|r[__builtin_ctz(m)];
  double t=1; for(int m=0;m<1<<d;m++){double c=(__builtin_popcount(m)&1)?-1:1; t-=2*c*be[__builtin_popcount(un[m])][0]; int rest=((1<<d)-1)^m; // disjoint late subsets, supports must be disjoint
    for(int k=rest;;k=(k-1)&rest){ if(!(un[k]&un[m])) t+=c*((__builtin_popcount(k)&1)?-1:1)*be[__builtin_popcount(un[m])][__builtin_popcount(un[k])]; if(!k)break; } } return t;}
int main(int c,char**a){int d=atoi(a[1]),L=atoi(a[2]),n=atoi(a[3]); mt19937 g(1); for(int i=0;i<70;i++)for(int j=0;j<70;j++)be[i][j]=exp(lgamma(i+1)+lgamma(j+1)-lgamma(i+j+2));
  double lo=9,hi=0,su=0; int got=0; vector<U> best; int s=0; for(int tr=0;got<n&&tr<n*4000;tr++){ vector<int> sl; for(int i=0;i<4*d;i++)sl.push_back(i%L); // relabel irrelevant
    shuffle(sl.begin(),sl.end(),g); vector<U> r(d,0); // repair by swaps
    bool ok=false; for(int it=0;it<400&&!ok;it++){ ok=true; for(int i=0;i<d&&ok;i++)for(int j=0;j<4&&ok;j++)for(int k=0;k<j;k++)if(sl[4*i+j]==sl[4*i+k]){swap(sl[4*i+j],sl[g()%(4*d)]);ok=false;break;} }
    if(!ok)continue; for(int i=0;i<4*d;i++)r[i/4]|=1u<<sl[i]; double p=P(r); got++; su+=p; lo=min(lo,p); if(p>hi){hi=p;best=r;} }
  for(int i=0;i<L;i++){int m=0;for(int j=0;j<4*d;j++)m+=(j%L==i);s+=m*(m-1)/2;}
  printf("d=%d L=%d s=%d  P min %.4f mean %.4f max %.4f\n",d,L,s,lo,su/got,hi);}
