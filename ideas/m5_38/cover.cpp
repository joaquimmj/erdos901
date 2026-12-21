// cover.cpp: local cover moments.  Random placement: s red vertices, h labelled free vertices, the rest blue (h<=4).  Edge J is relevant if J minus the free set is monochromatic;
// class = mask of its free vertices (+2^h if the outside part is blue).  X_c = #edges of class c.  Output: E[X_c1...X_cr] for c1<=...<=cr, r<=4, as a linear form in T.
// usage: cover types v h s out ; record: r, c1..c4 packed 5 bits each, type index, coef
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <unordered_map>
#include <cstdint>
using namespace std; struct Rec{int key,i;double c;}; double C[41][41];
int main(int ac,char**av){ FILE*f=fopen(av[1],"rb"); int v=atoi(av[2]),h=atoi(av[3]),s=atoi(av[4]),z[18]; for(int i=0;i<41;i++)for(int j=0;j<41;j++)C[i][j]=j>i?0:(j==0||j==i)?1:C[i-1][j-1]+C[i-1][j];
  double tot=C[v-h][s]; for(int t=0;t<h;t++)tot*=v-t; unordered_map<uint64_t,double> B; B.reserve(1<<21);
  while(fread(z,4,18,f)==18){ int r=z[0],idx=z[17],m[16],mask[4]={0,0,0,0}; for(int k=0;k<16;k++)m[k]=z[k+1];
    auto place=[&](auto&&self,int t,double w)->void{ if(t<h){ for(int k=0;k<16;k++)if(m[k]){ double w2=w*m[k]; m[k]--; for(int j=0;j<r;j++)if(k>>j&1)mask[j]|=1<<t; self(self,t+1,w2); for(int j=0;j<r;j++)if(k>>j&1)mask[j]&=~(1<<t); m[k]++; } return; }
      for(int col=0;col<(1<<r);col++){ int c[4]={0,0,0,0},red=0; bool ok=true; for(int j=0;j<r;j++){c[j]=mask[j]|((col>>j&1)<<h);if(j&&c[j]<c[j-1])ok=false;} if(!ok)continue;
        for(int k=1;k<16&&ok;k++)if(m[k]){ int a=col&k; if(a==0)red+=m[k]; else if(a!=k)ok=false; } if(!ok||red>s||s-red>m[0])continue;
        int key=r; for(int j=0;j<4;j++)key=key<<5|c[j]; B[((uint64_t)key<<16)|idx]+=w*C[m[0]][s-red]; } };
    place(place,0,1/tot); }
  fclose(f); FILE*o=fopen(av[5],"wb"); for(auto&p:B){Rec q{(int)(p.first>>16),(int)(p.first&0xffff),p.second};fwrite(&q,sizeof q,1,o);} fclose(o); }
