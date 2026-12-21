// Conditional Gram tensor. Partition: blocks inside e1 (sizes sum n) and outside (sum v-n).
// For profiles p,q (|e2 in block j| = p_j, same for e3): E[x_e1 X_p X_q] = sum_t T(t)*coef(p,q,t), t ordered Venn type.
// usage: gram n v b1,b2,.. c1,c2,..   prints profiles then "ip iq a b c d coef" (ordered type)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#include <array>
#include <functional>
using namespace std; typedef array<int,4> Ty; double Cb[64][64];
double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
vector<int> parse(char*s){vector<int>r; for(char*t=strtok(s,",");t;t=strtok(0,","))r.push_back(atoi(t)); return r;}
int main(int c,char**av){ int n=atoi(av[1]),v=atoi(av[2]); auto I=parse(av[3]),O=parse(av[4]); for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  vector<int> B=I; B.insert(B.end(),O.begin(),O.end()); int m=B.size(),mi=I.size();
  vector<vector<int>> P; vector<int> cur(m); function<void(int,int)> rec=[&](int j,int l){ if(j==m){if(!l)P.push_back(cur);return;} for(int x=0;x<=min(l,B[j]);x++){cur[j]=x;rec(j+1,l-x);} }; rec(0,n);
  printf("%zu\n",P.size()); for(auto&p:P){for(int x:p)printf("%d ",x);puts("");}
  for(size_t a=0;a<P.size();a++)for(size_t b=a;b<P.size();b++){ auto&p=P[a];auto&q=P[b]; int pi=0,qi=0; for(int j=0;j<mi;j++){pi+=p[j];qi+=q[j];}
    // distribution of (k_in,k_out)
    vector<double> in(n+1,0.),out(n+1,0.); in[0]=out[0]=1;
    for(int j=0;j<m;j++){ auto&w=j<mi?in:out; vector<double> z(n+1,0.); for(int k=0;k<=min(p[j],q[j]);k++){ double x=C(B[j],p[j])*C(p[j],k)*C(B[j]-p[j],q[j]-k); if(x)for(int l=0;l+k<=n;l++)z[l+k]+=w[l]*x; } w=z; }
    for(int x=0;x<=n;x++)if(in[x])for(int y=0;y<=n;y++)if(out[y]){ Ty t={x,pi-x,qi-x,y}; int po=n-pi,qo=n-qi;
      double tot=C(n,pi)*C(pi,x)*C(n-pi,qi-x)*C(v-n,po)*C(po,y)*C(v-n-po,qo-y); printf("%zu %zu %d %d %d %d %.17g\n",a,b,t[0],t[1],t[2],t[3],in[x]*out[y]/tot); } }
}
