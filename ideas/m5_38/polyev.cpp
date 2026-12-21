// polyev.cpp: evaluate polynomials given by monomials (index lists, degree<=4) on uint8 configurations, threaded.  Also column scale max_c |phi_c(X)|/sc_c  is done in python.
#include <thread>
#include <vector>
#include <cstdint>
using namespace std;
extern "C" void pev(const uint8_t*X,long n,int nc,const int*mono,const double*co,int nm,double*out,int nt){   // mono: nm x 4, padded with nc (value 1)
  auto f=[&](long a,long b){ double v[64]; for(long i=a;i<b;i++){ const uint8_t*x=X+i*nc; for(int j=0;j<nc;j++)v[j]=x[j]; v[nc]=1; double s=0; for(int k=0;k<nm;k++){const int*m=mono+4*k; s+=co[k]*v[m[0]]*v[m[1]]*v[m[2]]*v[m[3]];} out[i]=s; } };
  vector<thread> T; long q=(n+nt-1)/nt; for(int t=0;t<nt;t++) if(t*q<n) T.emplace_back(f,t*q,min(n,(t+1)*q)); for(auto&t:T)t.join(); }
