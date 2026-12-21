// Compare, on random n-uniform hypergraphs, two greedy colourings in a uniformly random vertex order.
// red  : red unless the vertex completes a red edge (Pluhar / Cherkashin-Kozik)
// sym  : fair coin unless the vertex completes a mono edge of one colour (then forced to the other colour)
// Both FAIL exactly at a vertex that completes a red edge AND a blue edge.  usage: symg n v t trials seed
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t S[2];
static inline uint64_t rnd(void){uint64_t s0=S[0],s1=S[1],r=s0+s1;s1^=s0;S[0]=((s0<<55)|(s0>>9))^s1^(s1<<14);S[1]=(s1<<36)|(s1>>28);return r;}
int main(int ac,char**av){int n=atoi(av[1]),v=atoi(av[2]);double t=atof(av[3]);int T=atoi(av[4]);S[0]=atoll(av[5])*0x9E3779B97F4A7C15ULL+7;S[1]=0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
 long k=(long)(t*ldexp(1,n-1)); int*E=malloc(sizeof(int)*k*n); int*deg=calloc(v,sizeof(int));
 for(long e=0;e<k;e++)for(int j=0;j<n;j++){int x;do{x=rnd()%v;int ok=1;for(int q=0;q<j;q++)if(E[e*n+q]==x){ok=0;break;}if(ok)break;}while(1);E[e*n+j]=x;deg[x]++;}
 long**inc=malloc(sizeof(long*)*v);int*f=calloc(v,sizeof(int));for(int x=0;x<v;x++)inc[x]=malloc(sizeof(long)*(deg[x]+1));
 for(long e=0;e<k;e++)for(int j=0;j<n;j++){int x=E[e*n+j];inc[x][f[x]++]=e;}
 int*ord=malloc(sizeof(int)*v);unsigned char*col=malloc(v);int*pr=malloc(sizeof(int)*k),*rd=malloc(sizeof(int)*k);
 long fl[2]={0,0};double forced[2]={0,0};
 for(int tr=0;tr<T;tr++){for(int i=0;i<v;i++)ord[i]=i;for(int i=v-1;i>0;i--){int j=rnd()%(i+1);int q=ord[i];ord[i]=ord[j];ord[j]=q;}
  for(int a=0;a<2;a++){for(long e=0;e<k;e++)pr[e]=rd[e]=0;int fail=0;
   for(int i=0;i<v&&!fail;i++){int x=ord[i],bR=0,bB=0;
    for(int q=0;q<deg[x];q++){long e=inc[x][q];if(pr[e]==n-1){if(rd[e]==n-1)bR=1;if(rd[e]==0)bB=1;}}
    int c; if(bR&&bB){fail=1;break;} else if(bR){c=0;forced[a]++;} else if(bB){c=1;forced[a]++;} else c=a==0?1:(int)(rnd()&1); // c=1 red
    col[x]=c;for(int q=0;q<deg[x];q++){long e=inc[x][q];pr[e]++;rd[e]+=c;}}
   fl[a]+=fail;}}
 double p1=exp(-(double)(n-1)*(n-1)/(v-1)); double sd=0;for(int x=0;x<v;x++)sd+=(double)deg[x]*deg[x];
 double pred=sd*p1*pow(4,1-n)/(2*n-1);
 printf("n=%2d v=%3d t=%5.2f k=%8ld  P(fail): red %.3f  sym %.3f   coin-model union bound %.3f   forced/run red %.0f sym %.1f\n",n,v,t,k,(double)fl[0]/T,(double)fl[1]/T,pred,forced[0]/T,forced[1]/T);}
