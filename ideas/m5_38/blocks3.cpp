// blocks3.cpp: cut-profile blocks (group G2 of blocks3.py, which holds the formulas).
// usage: blocks3 typesfile v s dmin out ; typesfile: 18 int32 per ordered type: r, 16 region sizes, orbit index, SORTED by orbit index
// out: 18 blocks, in the order mark (0 none, 1 x outside S, 2 x inside S), weight (0: one, 1: f(S)-1 or deg(x)-dmin), cell (0 scalar, 1 S-x, 2 (V-S)-x): int64 n, then n records (A,B,orbit,pad,coef), A<=B,
// where coef(A,B)+coef(B,A) is stored for A<B.   profile p = 2*|J∩S| + [x in J];  key = p (weight 1), 12*min+max (weight 0, scalar), 12*p1+p2 (weight 0, vector, edge 1 carries the vector)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace std; const int D=144; struct Rec{int a,b,i;float pad;double c;};
int main(int ac,char**av){ FILE*f=fopen(av[1],"rb"); int v=atoi(av[2]),s=atoi(av[3]),dm=atoi(av[4]); static double C[40][40],acc[18][D*D];
  for(int i=0;i<40;i++)for(int j=0;j<40;j++)C[i][j]=j>i?0:(j==0||j==i)?1:C[i-1][j-1]+C[i-1][j];
  vector<vector<Rec>> out(18); int z[18],cur=-1;
  auto flush=[&]{ for(int b=0;b<18;b++)for(int A=0;A<D;A++)for(int B=A;B<D;B++){ double c=acc[b][A*D+B]+(A<B?acc[b][B*D+A]:0); if(fabs(c)>1e-13)out[b].push_back({A,B,cur,0,c}); acc[b][A*D+B]=acc[b][B*D+A]=0; } };
  while(fread(z,4,18,f)==18){ int r=z[0],*m=z+1; if(z[17]!=cur){if(cur>=0)flush();cur=z[17];} if(r<2)continue;
    int R=1<<r,I2=r==4?2:1,k[16],tot2=0; for(int j=0;j<R;j++)if((j&1)&&(j>>I2&1))tot2+=m[j];           // I2 = edge whose vector is multiplied with that of edge 0
    auto leaf=[&](double p){ int a[4]={0},c=0; for(int j=0;j<R;j++){for(int i=0;i<r;i++)if(j>>i&1)a[i]+=k[j]; if((j&1)&&(j>>I2&1))c+=k[j];}
      auto put=[&](int mark,int x,double w){ int e[4],q[4]; for(int i=0;i<4;i++){e[i]=x>>i&1;q[i]=2*a[i]+e[i];}
        double g=1; int wt=r<4; if(r==2)g=mark?-dm:-1; if(r==3)g=mark?e[2]:(a[2]==0||a[2]==5); if(g==0)return; g*=p*w;
        for(int cell=0;cell<3;cell++){ double h=g; if(cell){ int in=(cell==1),cut=mark==(in?2:1),n=(in?s:v-s)-cut; if(n<=0)continue;
              int x0=(in?a[0]:5-a[0])-cut*e[0],x2=(in?a[I2]:5-a[I2])-cut*e[I2],cc=(in?c:tot2-c)-cut*e[0]*e[I2]; h*=cc-double(x0)*x2/n; }
          int A,B; if(wt){A=q[0];B=q[1];} else if(cell){A=12*q[0]+q[1];B=12*q[2]+q[3];} else {A=12*min(q[0],q[1])+max(q[0],q[1]);B=12*min(q[2],q[3])+max(q[2],q[3]);}
          acc[mark*6+wt*3+cell][A*D+B]+=h; } };
      put(0,0,1); for(int j=0;j<R;j++){ if(m[j]>k[j])put(1,j,double(m[j]-k[j])/(v-s)); if(k[j])put(2,j,double(k[j])/s); } };
    auto rec=[&](auto&self,int j,int left,double p)->void{ if(j==0){ if(left<=m[0]){k[0]=left;leaf(p*C[m[0]][left]);} return; } for(k[j]=0;k[j]<=min(m[j],left);k[j]++)self(self,j-1,left-k[j],p*C[m[j]][k[j]]); };
    rec(rec,R-1,s,1/C[v][s]); }
  flush(); fclose(f); FILE*o=fopen(av[5],"wb"); for(auto&b:out){int64_t n=b.size(); fwrite(&n,8,1,o); if(fwrite(b.data(),sizeof(Rec),n,o)!=(size_t)n)return 1;} return fclose(o); }
