// seg.cpp: segment panels.  Uniform random order of the v vertices, cut into consecutive cells 0..m+1 of sizes D: cell 0 = permanently red, last = permanently blue, cells 1..m = free segments (ordered inside).
// B = #edges in cell 0 + #edges in last cell + #{(G,H): G&H={x}, x free, G-x before x, H-x after x} - 1 >= 0 for non-2-colourable H (greedy argument).  Profile p(J) = numbers of vertices of J in the cells.
// Matrix E[B n n^T] with n_p = #edges of profile p.   usage: seg types v out D0 D1 ... ; output records (a,b,type,coef), profile key base 6 on cells 0..m
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <unordered_map>
#include <cstdint>
using namespace std; struct Rec{int a,b,i;float pad;double c;};
int main(int ac,char**av){ FILE*f=fopen(av[1],"rb"); int v=atoi(av[2]),M=ac-4,D[8]; for(int c=0;c<M;c++)D[c]=atoi(av[4+c]); double F[41]; F[0]=1; for(int i=1;i<41;i++)F[i]=F[i-1]*i;
  int pw[8]; pw[0]=1; for(int c=1;c<8;c++)pw[c]=pw[c-1]*6; unordered_map<uint64_t,double> B; B.reserve(1<<20); int z[18];
  // allowed cells [lo,hi] for each region; q = pivot cell with g',h' counted there
  auto run=[&](const int*m,int idx,double wt,int mode,int q){ // mode 0 constant, 1 G in cell 0, 2 G in last cell, 3 pivot in cell q
    int used[8]={0}, lo[16],hi[16]; vector<int> reg; int px=-1; int mm[16]; for(int r=0;r<16;r++)mm[r]=m[r];
    if(mode==3){ for(int r=12;r<16;r++)if(mm[r]){px=r;mm[r]--;} used[q]++; }
    for(int r=1;r<16;r++){ lo[r]=0;hi[r]=M-1; if((r&4)&&mode==1)hi[r]=0; if((r&4)&&mode==2)lo[r]=M-1; if(mode==3){if(r&4)hi[r]=q;if(r&8)lo[r]=q;} if(mm[r])reg.push_back(r); }
    int ka=0,kb=0; if(px>=0){if(px&1)ka+=pw[q]*(q<M-1);if(px&2)kb+=pw[q]*(q<M-1);} int tot=0; for(int r=1;r<16;r++)tot+=m[r]; double base=wt*F[v-tot]/F[v];
    auto rec=[&](auto&&self,size_t k,int c,int left,int a,int b,int gq,int hq,double w)->void{
      if(k==reg.size()){ for(int e=0;e<M;e++){ if(used[e]>D[e])return; w*=F[D[e]]/F[D[e]-used[e]]; } if(mode==3)w*=F[gq]*F[hq]/F[gq+hq+1]; B[((uint64_t)a<<40)|((uint64_t)b<<20)|idx]+=w*base; return; }
      int r=reg[k]; if(c>hi[r])return; int kk=c<M-1?pw[c]:0; for(int n=(c==hi[r]?left:0);n<=left;n++){ if(used[c]+n>D[c])break; used[c]+=n; double w2=w/F[n]; int a2=a+(r&1?n*kk:0),b2=b+(r&2?n*kk:0),g2=gq,h2=hq; if(mode==3&&c==q){if(r&4)g2+=n;if(r&8)h2+=n;}
        if(n==left)self(self,k+1,k+1<reg.size()?lo[reg[k+1]]:0,k+1<reg.size()?mm[reg[k+1]]:0,a2,b2,g2,h2,w2); else self(self,k,c+1,left-n,a2,b2,g2,h2,w2); used[c]-=n; } };
    double w0=1; for(int r:reg)w0*=F[mm[r]]; if(mode==3)w0*=1; rec(rec,0,reg.size()?lo[reg[0]]:0,reg.size()?mm[reg[0]]:0,ka,kb,0,0,w0); };
  while(fread(z,4,18,f)==18){ int r=z[0],*m=z+1,idx=z[17]; if(r==2)run(m,idx,-1,0,0); if(r==3){run(m,idx,1,1,0);run(m,idx,1,2,0);} if(r==4&&m[12]+m[13]+m[14]+m[15]==1)for(int q=1;q<M-1;q++)run(m,idx,1,3,q); }
  fclose(f); FILE*o=fopen(av[3],"wb"); for(auto&p:B)if(fabs(p.second)>1e-15){Rec q{(int)(p.first>>40),(int)(p.first>>20&0xfffff),(int)(p.first&0xfffff),0,p.second};fwrite(&q,sizeof q,1,o);} fclose(o); }
