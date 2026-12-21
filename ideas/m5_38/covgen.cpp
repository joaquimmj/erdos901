// covgen.cpp h N sym out : all covering count vectors X (2*2^h classes: red masks then blue masks) with total<=N, one per symmetry orbit (free permutations, and red/blue swap if sym=1), as uint8
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cstring>
using namespace std; int H,nc,N; vector<vector<int>> G; FILE*o; unsigned char x[32]; long cnt=0; vector<unsigned char> buf;
void emit(){ for(int A=0;A<H;A++){ bool ok=false; for(int U=0;U<H&&!ok;U++) ok=((U&~A)==0&&x[U])||((U&A)==0&&x[H+U]); if(!ok)return; }
  for(auto&g:G){ for(int i=0;i<nc;i++){ int a=x[i],b=x[g[i]]; if(b<a)break; if(b>a)return; } } cnt++; buf.insert(buf.end(),x,x+nc); if(buf.size()>1<<24){fwrite(buf.data(),1,buf.size(),o);buf.clear();} }
void rec(int i,int left){ if(i==nc-1){ for(int a=0;a<=left;a++){x[i]=a;emit();} x[i]=0; return; } for(int a=0;a<=left;a++){ x[i]=a; rec(i+1,left-a);} x[i]=0; }
int main(int ac,char**av){ int h=atoi(av[1]); N=atoi(av[2]); int sym=atoi(av[3]); H=1<<h; nc=2*H; vector<int> p(h); for(int i=0;i<h;i++)p[i]=i;
  do{ vector<int> q(H); for(int m=0;m<H;m++){ int r=0; for(int t=0;t<h;t++)if(m>>t&1)r|=1<<p[t]; q[m]=r; } for(int f=0;f<=sym;f++){ vector<int> g(nc); for(int m=0;m<H;m++){ g[m]=f?H+q[m]:q[m]; g[H+m]=f?q[m]:H+q[m]; } G.push_back(g);} }while(next_permutation(p.begin(),p.end()));
  o=fopen(av[4],"wb"); rec(0,N); fwrite(buf.data(),1,buf.size(),o); fclose(o); fprintf(stderr,"%ld configs\n",cnt); }
