// loc.cpp: localised squares.  For fixed e1 (edge E) and a random set S with |S|=s, |S∩E|=e, or a random vertex x / pair xy (guest), the kernel
//   sum over F,G,H of  k_R(F,G) 1[F occupancy a] 1[G occupancy b] * (w(H) summed over H  -  c)       with w(H) = [H⊂S or H∩S=∅]  (c=1)   or [x∈H] (c=dmin) or [xy⊂H] (c=1)
// cells of (E,S): 0: neither, 1: E only, 2: S only, 3: both.   k_R = prod_{r in R} (|F∩G∩cell r| - |F∩r||G∩r|/|r|).
// output: per block (e,R) a sparse list (a,b,type,coef).  usage: loc typesfile v s e c mode(0 cut,1 guest) out ; types: 18 ints per ordered type: r, 16 sizes, index
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <unordered_map>
#include <cstdint>
using namespace std; double C[40][40];
struct Rec{int a,b,i;float pad;double c;};
int main(int ac,char**av){ FILE*f=fopen(av[1],"rb"); int v=atoi(av[2]),s=atoi(av[3]),e=atoi(av[4]); double cst=atof(av[5]); int mode=atoi(av[6]);
  for(int i=0;i<40;i++)for(int j=0;j<40;j++)C[i][j]=j>i?0:(j==0||j==i)?1:C[i-1][j-1]+C[i-1][j];
  vector<unordered_map<uint64_t,double>> B(16); int cell[4]={v-5-(s-e),5-e,s-e,e}; for(int q:cell)if(q<0)return 1; double tot=C[5][e]*C[v-5][s-e]; int z[18];
  auto emit=[&](const int*m,int nb,int idx,double wt,int needH){ // enumerate S: k[j] vertices of region j in S ; needH: 0 none, 1 H⊂S, 2 H∩S=∅ (H = bit 3)
    int R=1<<nb,k[16]; double pr[17]; pr[0]=wt/tot; int left[17]; // recursion over regions
    struct Rc{};
    // iterative DFS
    int lo[16],hi[16]; for(int j=0;j<R;j++){lo[j]=0;hi[j]=m[j];if(needH&&(j>>3&1)){if(needH==1)lo[j]=m[j];else hi[j]=0;}}
    int d=0; for(int j=0;j<R;j++)k[j]=lo[j]-1; int cntE[17]={0},cntS[17]={0};
    while(d>=0){ if(++k[d]>hi[d]){k[d]=lo[d]-1;d--;continue;} cntS[d+1]=cntS[d]+k[d];cntE[d+1]=cntE[d]+((d&1)?k[d]:0); if(cntS[d+1]>s||cntE[d+1]>e){k[d]=lo[d]-1;d--;continue;} pr[d+1]=pr[d]*C[m[d]][k[d]];
      if(d==R-1){ if(cntS[R]==s&&cntE[R]==e){ int x[4]={0},y[4]={0},c[4]={0}; for(int j=0;j<R;j++)for(int in=0;in<2;in++){int n=in?k[j]:m[j]-k[j];if(!n)continue;int q=(j&1)|(in<<1);if(j&2)x[q]+=n;if(j&4)y[q]+=n;if((j&6)==6)c[q]+=n;}
          int A=((x[0]*6+x[1])*6+x[2])*6+x[3],Bb=((y[0]*6+y[1])*6+y[2])*6+y[3]; double cen[4];bool nz[4];for(int q=0;q<4;q++){nz[q]=x[q]>0&&y[q]>0&&x[q]<cell[q]&&y[q]<cell[q];cen[q]=nz[q]?c[q]-double(x[q])*y[q]/cell[q]:0;}
          uint64_t key=((uint64_t)A<<32)|((uint64_t)Bb<<16)|idx; for(int Rr=0;Rr<16;Rr++){double w=pr[R];bool ok=true;for(int q=0;q<4;q++)if(Rr>>q&1){if(!nz[q]){ok=false;break;}w*=cen[q];}if(ok)B[Rr][key]+=w;} } continue; }
      d++; k[d]=lo[d]-1; } };
  while(fread(z,4,18,f)==18){ int r=z[0],*m=z+1,idx=z[17]; 
    if(r==4){ if(mode==0){emit(m,4,idx,1,1);emit(m,4,idx,1,2);} else { int mm[16]; /* guest: S has 1 or 2 points, all inside H */ for(int j=0;j<16;j++)mm[j]=m[j]; // need S⊂H: hi=0 outside H
          // reuse emit with needH=2 on the complement: flip membership of H bit
          int fl[16];for(int j=0;j<16;j++)fl[j^8]=mm[j]; emit(fl,4,idx,1,2);} }
    if(r==3)emit(m,3,idx,-cst,0); }
  fclose(f); FILE*o=fopen(av[7],"wb"); for(int R=0;R<16;R++){long n=0;for(auto&p:B[R])if(fabs(p.second)>1e-13)n++;fwrite(&n,8,1,o);for(auto&p:B[R])if(fabs(p.second)>1e-13){Rec q{(int)(p.first>>32),(int)(p.first>>16&0xffff),(int)(p.first&0xffff),0,p.second};fwrite(&q,sizeof q,1,o);}} fclose(o); }
