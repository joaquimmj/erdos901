// lift.cpp: pair-pair moment matrix on k labelled distinct vertices.  stdin: int32 k, n, then n rows of 17 (16 region sizes, orbit). stdout: records (int32 p,q,i, pad, double c).
// key p = 6*word + |e∩e'|, word base 4 (first point most significant, digit = region 0 none 1 e only 2 e' only 3 both), reduced to min over the swap e<->e'
#include <cstdio>
#include <vector>
#include <map>
#include <unordered_map>
#include <cstdint>
#include <algorithm>
using namespace std;
int k; unordered_map<uint64_t,double> A; int m[16],I,J,orb;
int swp(int p){int i=p%6,a=p/6,r=0,f=1;for(int j=0;j<k;j++){int d=a%4;a/=4;if(d==1||d==2)d=3-d;r+=d*f;f*=4;}return 6*r+i;}
vector<int> rep;
void go(int j,double w,int a,int b){ if(j==k){int p=rep[6*a+I],q=rep[6*b+J]; if(p>q)return; A[(((uint64_t)p<<20|q)<<12)|orb]+=w; return;}   // the matrix is symmetric after folding: only p<=q kept
  for(int u=0;u<16;u++)if(m[u]){double c=m[u];m[u]--;go(j+1,w*c,4*a+(u&3),4*b+(u>>2));m[u]++;}}
int main(){int n;if(fread(&k,4,1,stdin)!=1||fread(&n,4,1,stdin)!=1)return 1;int nk=6;for(int j=0;j<k;j++)nk*=4;rep.resize(nk);for(int p=0;p<nk;p++)rep[p]=min(p,swp(p));
  int z[17];for(int r=0;r<n;r++){if(fread(z,4,17,stdin)!=17)return 1;for(int u=0;u<16;u++)m[u]=z[u];orb=z[16];I=m[3]+m[7]+m[11]+m[15];J=m[12]+m[13]+m[14]+m[15];go(0,1,0,0);}
  for(auto&e:A){int32_t h[4]={(int)(e.first>>32),(int)(e.first>>12&0xfffff),(int)(e.first&0xfff),0};fwrite(h,4,4,stdout);fwrite(&e.second,8,1,stdout);} }
