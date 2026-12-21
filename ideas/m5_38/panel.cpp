// panel.cpp: coefficients of the panel blocks (definition and formulas: header of panel.py).
// usage: panel v s h N out < types ; types: 18 int32 per ordered r-type: r, 16 region sizes (index = bitmask of the edges containing the vertex), variable index
// out: for each kernel 0 plain, 1 red, 2 blue, 3 red x blue: int64 n, then n records (p,q,i,0,coef), p = a<<h|mask, p<=q, the coefficient of an off-diagonal pair is doubled
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <vector>
using namespace std; double C[41][41]; int v,s,h,t,N,np; int id[6][1<<6]; vector<int> key; vector<double> X[4];
struct Rec{int p,q,i,pad;double c;};
struct Ev{int R,idx,J,forbid[6],red,blue;double wt;};   // position k of the free zone may not hold a vertex of the edges forbid[k]; position J holds the pivot; the edges in `red` have their other vertices red, those in `blue` blue
static void leaf(const Ev&e,const int*m,int E,int F,double w){
  int k[16]={0},K=0; for(int r=4;r<e.R;r++)if(m[r]&&(r&e.red)){k[r]=m[r];K+=m[r];}   // regions 4.. of the remaining vertices are entirely red or entirely blue
  int R1=0,R2=0,R3=0,B1=0,B2=0,B3=0; for(int r=4;r<e.R;r++){int b=m[r]-k[r];if((r&3)==1){R1+=k[r];B1+=b;}if((r&3)==2){R2+=k[r];B2+=b;}if((r&3)==3){R3+=k[r];B3+=b;}}
  w/=C[v-h][s];
  for(int a=0;a<=m[1];a++)for(int b=0;b<=m[2];b++)for(int c=0;c<=m[3];c++){ int z=s-K-a-b-c; if(z<0||z>m[0])continue;
    int cr=R3+c,cb=B3+m[3]-c,ra=R1+a+cr,rb=R2+b+cr,ba=B1+m[1]-a+cb,bb=B2+m[2]-b+cb; int p=id[ra][E],q=id[rb][F]; if(p>q)continue;
    double x=w*C[m[0]][z]*C[m[1]][a]*C[m[2]][b]*C[m[3]][c]*(p<q?2:1); long o=((long)p*np+q)*N+e.idx; X[0][o]+=x;
    bool nr=ra&&rb&&ra<s&&rb<s,nb=ba&&bb&&ba<t&&bb<t; double kr=nr?cr-double(ra)*rb/s:0,kb=nb?cb-double(ba)*bb/t:0; if(nr)X[1][o]+=x*kr; if(nb)X[2][o]+=x*kb; if(nr&&nb)X[3][o]+=x*kr*kb; } }
static void word(const Ev&e,int*m,int k,int E,int F,double w){
  if(k==h){leaf(e,m,E,F,w);return;}
  for(int r=0;r<e.R;r++){ if(!m[r]||(k==e.J?(r&12)!=12:(r&e.forbid[k])!=0))continue; double x=w*m[r]/(v-k); m[r]--; word(e,m,k+1,E|(r&1)<<k,F|(r>>1&1)<<k,x); m[r]++; } }
int main(int ac,char**av){ v=atoi(av[1]);s=atoi(av[2]);h=atoi(av[3]);N=atoi(av[4]);t=v-s-h; if(s<0||t<0||h>6||v>40)return 1;
  for(int i=0;i<41;i++)for(int j=0;j<41;j++)C[i][j]=j>i?0:(j==0||j==i)?1:C[i-1][j-1]+C[i-1][j];
  for(int a=0;a<6;a++)for(int b=0;b<1<<h;b++){int q=5-a-__builtin_popcount(b);id[a][b]=(a<=s&&q>=0&&q<=t)?(key.push_back(a<<h|b),np++):-1;} for(auto&x:X)x.assign((long)np*np*N,0.);
  int z[18]; while(fread(z,4,18,stdin)==18){ int*m=z+1; Ev e; e.R=1<<z[0]; e.idx=z[17]; e.J=-1;
    if(z[0]==4&&m[12]+m[13]+m[14]+m[15]==1) for(e.J=0;e.J<h;e.J++){ for(int k=0;k<h;k++)e.forbid[k]=k<e.J?8:4; e.red=4;e.blue=8; word(e,m,0,0,0,1.); }
    if(z[0]==3){ for(int k=0;k<h;k++)e.forbid[k]=4; e.red=4;e.blue=0; word(e,m,0,0,0,1.); e.red=0;e.blue=4; word(e,m,0,0,0,1.); }
    if(z[0]==2){ for(int k=0;k<h;k++)e.forbid[k]=0; e.red=e.blue=0; word(e,m,0,0,0,-1.); } }
  FILE*o=fopen(av[5],"wb"); for(auto&x:X){ vector<Rec> out; for(int p=0;p<np;p++)for(int q=p;q<np;q++)for(int i=0;i<N;i++){double c=x[((long)p*np+q)*N+i];if(fabs(c)>1e-14)out.push_back({key[p],key[q],i,0,c});} int64_t n=out.size(); fwrite(&n,8,1,o); fwrite(out.data(),sizeof(Rec),n,o); } return fclose(o); }
