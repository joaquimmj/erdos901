// number of isomorphism types of ordered-up-to-permutation 4-tuples of 5-sets (union <= v), and of those with a marked vertex
#include <cstdio>
#include <set>
#include <array>
#include <vector>
#include <algorithm>
#include <cstdlib>
using namespace std; typedef array<signed char,16> A; int n=5,v; set<vector<signed char>> S,S1,S1n; int PM[24][16],np=0; long tot=0;
void done(A&m,int un){ if(un>v)return; tot++; m[0]=v-un; vector<signed char> b; for(int p=0;p<24;p++){vector<signed char> c(16);for(int k=0;k<16;k++)c[PM[p][k]]=m[k]; if(b.empty()||c<b)b=c;} if(!S.insert(b).second)return;
  A q; copy(b.begin(),b.end(),q.begin()); for(int x=0;x<16;x++)if(q[x]>0){vector<signed char> bb;for(int p=0;p<24;p++){vector<signed char> c(17);for(int k=0;k<16;k++)c[PM[p][k]]=q[k];c[16]=PM[p][x];if(bb.empty()||c<bb)bb=c;}S1.insert(bb);} }
void rec(int k,A&m,array<int,4> r,int un){ if(k==0){ for(int j=0;j<4;j++)m[1<<j]=r[j]; int u=un; for(int j=0;j<4;j++)u+=r[j]; done(m,u); return;} if(__builtin_popcount(k)<2){rec(k-1,m,r,un);return;}
  int mx=5; for(int j=0;j<4;j++)if(k>>j&1)mx=min(mx,r[j]); for(int c=0;c<=mx;c++){auto q=r;for(int j=0;j<4;j++)if(k>>j&1)q[j]-=c; m[k]=c; rec(k-1,m,q,un+c);} m[k]=0;}
int main(int c,char**a){v=atoi(a[1]); int p[4]={0,1,2,3}; do{for(int k=0;k<16;k++){int r=0;for(int j=0;j<4;j++)if(k>>j&1)r|=1<<p[j];PM[np][k]=r;}np++;}while(next_permutation(p,p+4)); A m{}; rec(15,m,{5,5,5,5},0); printf("v=%d ordered 4-types %ld, canonical %zu, with a marked vertex %zu\n",v,tot,S.size(),S1.size());}
