#include <bits/stdc++.h>
using namespace std; typedef unsigned U; mt19937_64 R(5);
int main(int n,char**A){int v=atoi(A[1]);vector<U>E;for(int i=2;i<n;i++)E.push_back(atoi(A[i]));
 vector<int>p(v);iota(p.begin(),p.end(),0);int N=300000;double c[6]={},d[6]={};
 for(int t=0;t<N;t++){shuffle(p.begin(),p.end(),R);U last=0;/*verts last in some edge*/int pos[32];for(int i=0;i<v;i++)pos[p[i]]=i;
  auto srt=[&](U e){array<int,5>a;int k=0;for(int x=0;x<v;x++)if(e>>x&1)a[k++]=pos[x];sort(a.begin(),a.end());return a;};
  vector<array<int,5>>S;vector<U>P;for(U e:E){auto a=srt(e);S.push_back(a);U q=0;for(int z:a)q|=1u<<z;P.push_back(q);}
  set<int>piv[6];
  for(size_t g=0;g<E.size();g++){int j=0;for(;j<5;j++){bool ok=0;for(size_t f=0;f<E.size();f++)if(S[f][4]==S[g][j]&&(P[f]&P[g])==(1u<<S[g][j]))ok=1;if(!ok)break;piv[j+1].insert(S[g][0]);}}
  for(int j=1;j<=5;j++)c[j]+=piv[j].size(),d[j]+=!piv[j].empty();}
 for(int j=1;j<=5;j++)printf("level %d: E#pivots=%.3f P=%.3f\n",j,c[j]/N,d[j]/N);}
