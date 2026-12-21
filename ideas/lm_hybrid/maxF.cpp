// Local search: largest value of the bound F (expcut.py) over actual pair-covering 5-uniform hypergraphs with K edges on v vertices.
// usage: maxF v K iterations seed [out]
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <cmath>
#include <algorithm>
using namespace std; typedef unsigned U; int v,K; const int n=5; vector<U> E;
struct Nd{double w,a[4],b[5];}; vector<Nd> nd; vector<double> X,WX;
void gl(int m,vector<double>&x,vector<double>&w){ x.resize(m);w.resize(m); for(int i=0;i<m;i++){ double z=cos(M_PI*(i+.75)/(m+.5)),pp; for(int it=0;it<100;it++){double p1=1,p2=0; for(int j=0;j<m;j++){double p3=p2;p2=p1;p1=((2*j+1)*z*p2-j*p3)/(j+1);} pp=m*(z*p1-p2)/(z*z-1); double d=p1/pp; z-=d; if(fabs(d)<1e-15)break;} x[i]=(1+z)/2; w[i]=1/((1-z*z)*pp*pp);} }
double F(double*st=0){ long N1=0,TA[4]={0,0,0,0},TB[5]={0,0,0,0,0}; for(U g:E)for(U R:E){ U p=g&R; if(!p||(p&(p-1)))continue; N1++; for(U h:E){ U q=h&g; if(!q||(q&(q-1)))continue; int k=__builtin_popcount(h&R&~g); if(q==p){if(h!=R)TA[k]++;} else TB[k]++; } }
  if(!N1)return 0; double r=N1/double(K*n),up=0; for(size_t i=0;i<X.size();i++)up+=WX[i]*K*n*pow(1-X[i],4)*(1-pow(1-pow(X[i],4),r)); double lo=0; for(auto&d:nd){ double S=0; for(int k=0;k<4;k++)S+=TA[k]*d.a[k]/N1; for(int k=0;k<4;k++)S+=TB[k]*d.b[k]/(4*N1); double s4=TB[4]/(4.*N1); /* capped weight for k=4: S0=S/(1-s4) approx */ if(s4>=1)continue; S=(S+s4)/(1-s4); lo+=d.w*exp(-S); }
  lo*=4*N1; if(st){st[0]=N1;st[1]=up;st[2]=lo;for(int k=0;k<4;k++)st[3+k]=TA[k];for(int k=0;k<5;k++)st[7+k]=TB[k];} return up-lo; }
int main(int c,char**a){ v=atoi(a[1]);K=atoi(a[2]);long I=atol(a[3]); mt19937_64 g(atoi(a[4])); vector<double> u,wu,t,wt; gl(12,X,WX);gl(8,u,wu);gl(3,t,wt);
  for(int i=0;i<12;i++)for(int j=0;j<8;j++)for(int k=0;k<3;k++){ Nd d; double x=X[i],y=x+(1-x)*u[j]; d.w=WX[i]*wu[j]*(1-x)*wt[k]*pow(1-y,3)*pow(x,4); for(int q=0;q<4;q++)d.a[q]=-log(1-t[k]*pow(x,4-q)); for(int q=0;q<4;q++)d.b[q]=-log(1-pow(y,4-q)); nd.push_back(d); }
  vector<vector<int>> cod(v,vector<int>(v,0)); vector<int> deg(v,0); int unc=v*(v-1)/2; auto add=[&](U e,int s){for(int i=0;i<v;i++)if(e>>i&1){deg[i]+=s;for(int j=0;j<i;j++)if(e>>j&1){int&q=cod[i][j]; if(q==0&&s>0)unc--; q+=s; if(q==0)unc++;}}};
  for(int k=0;k<K;k++){U e=0;while(__builtin_popcount(e)<n)e|=1u<<(g()%v);E.push_back(e);add(e,1);} uniform_real_distribution<double> R(0,1); double f=F(),best=-1; vector<U> B;
  for(long it=0;it<I;it++){ double T=.03*(1-double(it)/I)+1e-4; int k=g()%K; U o=E[k],e=o; int x,y,m=1+(g()%4==0); while(m--){do x=g()%v; while(!(e>>x&1)); do y=g()%v; while(e>>y&1); e^=1u<<x|1u<<y;} if(find(E.begin(),E.end(),e)!=E.end())continue; int u0=unc; add(o,-1);add(e,1); E[k]=e; double f2=f, pen=.03*(unc-u0); if(pen/T>20){add(e,-1);add(o,1);E[k]=o;continue;} f2=F(); if(f2-pen>=f||R(g)<exp((f2-pen-f)/T)){f=f2; if(unc==0&&f>best){best=f;B=E;}}else{add(e,-1);add(o,1);E[k]=o;} }
  if(best<0){printf("no covering found\n");return 0;} E=B; double s[12]; F(s); vector<int> dg(v,0); for(U e:E)for(int i=0;i<v;i++)dg[i]+=e>>i&1; sort(dg.begin(),dg.end()); int Ni[6]={0}; for(U a1:E)for(U b:E)Ni[__builtin_popcount(a1&b)]++;
  printf("v %d K %d best F %.4f N1 %g up %.4f loss %.4f TA %g %g %g %g TB %g %g %g %g %g | N_i %d %d %d %d %d | deg",v,K,best,s[0],s[1],s[2],s[3],s[4],s[5],s[6],s[7],s[8],s[9],s[10],s[11],Ni[0],Ni[1],Ni[2],Ni[3],Ni[4]); for(int d:dg)printf(" %d",d); puts("");
  if(c>5){FILE*f=fopen(a[5],"w"); for(U e:E){for(int i=0;i<v;i++)if(e>>i&1)fprintf(f,"%d ",i);fprintf(f,"\n");}fclose(f);} }
