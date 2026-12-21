// cube.cpp: cube blocks.  Random placement: s red vertices, h free vertices (labelled 0..h-1), the rest blue.  S_i = red + {free t : bit t of i}.  f_i = #edges inside S_i or outside S_i (>=1).
// n_p = #edges of profile p=(#red)<<h|mask of free vertices.  Matrix  E[ (f_i-c1)(f_j-c2) n n^T ]  is PSD if (f_i-c1)(f_j-c2)>=0 always: c1=c2=1, or i=j and c2=c1+1.
// types: 18 ints: r, 16 region sizes, orbit index.   usage: cube types v h s i j c1 c2 out
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <unordered_map>
#include <cstdint>
using namespace std; struct Rec{int a,b,i;float pad;double c;}; double C[41][41];
int main(int ac,char**av){ FILE*f=fopen(av[1],"rb"); int v=atoi(av[2]),h=atoi(av[3]),s=atoi(av[4]),I=atoi(av[5]),J=atoi(av[6]); double c1=atof(av[7]),c2=atof(av[8]);
  for(int i=0;i<41;i++)for(int j=0;j<41;j++)C[i][j]=j>i?0:(j==0||j==i)?1:C[i-1][j-1]+C[i-1][j];
  double tot=C[v-h][s]; for(int t=0;t<h;t++)tot*=v-t; unordered_map<uint64_t,double> B; B.reserve(1<<20); int z[18];
  // g,hh: 0 no condition, 1 inside, 2 outside; G=bit2 tested on set A, H=bit3 tested on set D
  auto emit=[&](const int*m0,int idx,double wt,int g,int A,int hh,int D){
    int m[16],mask[2]={0,0}; for(int r=0;r<16;r++)m[r]=m0[r]; vector<int> reg; for(int r=1;r<16;r++)if(m0[r])reg.push_back(r); int force[16];   // -1 free, 1 red, 0 blue, -2 impossible
    for(int r=0;r<16;r++){force[r]=-1; auto F=[&](int x){if(force[r]==-1)force[r]=x;else if(force[r]!=x)force[r]=-2;}; if((r&4)&&g)F(g==1);if((r&8)&&hh)F(hh==1); if(m0[r]&&force[r]==-2&&m0[r]>h)return;}
    int n=reg.size();
    auto reds=[&](auto&&self,int k,int left,int a,int b,double w)->void{ if(k==n){ if(left<0||left>m[0])return; uint64_t key=((uint64_t)((a<<h)|mask[0])<<40)|((uint64_t)((b<<h)|mask[1])<<20)|idx; B[key]+=w*C[m[0]][left]; return; }
      int r=reg[k],lo=0,hi=m[r]; if(force[r]==1)lo=hi; else if(force[r]==0)hi=0; else if(force[r]==-2){if(m[r])return;}
      for(int q=lo;q<=hi&&q<=left;q++)self(self,k+1,left-q,a+(r&1?q:0),b+(r&2?q:0),w*C[m[r]][q]); };
    auto place=[&](auto&&self,int t,double w)->void{ if(t==h){reds(reds,0,s,0,0,w);return;}
      for(int r=0;r<16;r++)if(m[r]){ if((r&4)&&g&&((A>>t&1)!=(g==1)))continue; if((r&8)&&hh&&((D>>t&1)!=(hh==1)))continue; double w2=w*m[r]; m[r]--; if(r&1)mask[0]|=1<<t; if(r&2)mask[1]|=1<<t; self(self,t+1,w2); if(r&1)mask[0]&=~(1<<t); if(r&2)mask[1]&=~(1<<t); m[r]++; } };
    place(place,0,wt/tot); };
  while(fread(z,4,18,f)==18){ int r=z[0],*m=z+1,idx=z[17]; if(r==4)for(int g=1;g<3;g++)for(int q=1;q<3;q++)emit(m,idx,1,g,I,q,J); if(r==3)for(int g=1;g<3;g++){emit(m,idx,-c2,g,I,0,0);emit(m,idx,-c1,g,J,0,0);} if(r==2)emit(m,idx,c1*c2,0,0,0,0); }
  fclose(f); FILE*o=fopen(av[9],"wb"); for(auto&p:B)if(fabs(p.second)>1e-14){Rec q{(int)(p.first>>40),(int)(p.first>>20&0xfffff),(int)(p.first&0xfffff),0,p.second};fwrite(&q,sizeof q,1,o);} fclose(o); }
