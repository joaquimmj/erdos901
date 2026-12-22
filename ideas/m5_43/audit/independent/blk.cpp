// loc and panel blocks, written from SPEC42.md sections 2.2, 4.4, 4.6. stdin: v; types; blocks. stdout: per block denominator and numerators per slot.
#include <gmpxx.h>
#include <cstdio>
#include <iostream>
#include <vector>
#include <string>
#include <cstdlib>
using namespace std; typedef long long ll;
struct Ty{int r; int slot; int m[16];};
ll B[40][40];
struct Blk{ string f; int s,e,mode,h,kappa; vector<int>R; int n; vector<int> idx; vector<mpz_class> Z; vector<mpz_class> out; mpz_class den; };
int v,nslot; vector<Ty> T; Blk*cur; const Ty*ty;
inline void add(int kx,int ky,ll num){ if(!num)return; int a=cur->idx[kx],b=cur->idx[ky]; if(a<0||b<0)return; mpz_class&o=cur->out[ty->slot]; const mpz_class&z=cur->Z[a*cur->n+b];
  if(num>0) mpz_addmul_ui(o.get_mpz_t(),z.get_mpz_t(),num); else mpz_submul_ui(o.get_mpz_t(),z.get_mpz_t(),-num); }
// ---- loc
int sz[4]; 
void locleaf(const int*k,ll w,int sign,const vector<Blk*>&grp){
  int x[4]={0},y[4]={0},t[4]={0}; int n=1<<ty->r;
  for(int u=0;u<n;u++){ int a=ty->m[u]; if(!a)continue; int c=u&1, in=k[u],ou=a-in;
    if(u&2){x[c+2]+=in;x[c]+=ou;} if(u&4){y[c+2]+=in;y[c]+=ou;} if((u&6)==6){t[c+2]+=in;t[c]+=ou;} }
  int kx=x[0]+6*(x[1]+6*(x[2]+6*x[3])),ky=y[0]+6*(y[1]+6*(y[2]+6*y[3]));
  for(Blk*b:grp){ cur=b; ll q=w*sign; for(int c:b->R) q*=t[c]*sz[c]-x[c]*y[c]; add(kx,ky,q);} }
void locrec(int u,int*k,int ls,int le,ll w,int sign,int cond,const vector<Blk*>&grp){
  int n=1<<ty->r; if(ls<0||le<0)return;
  if(u==n){ if(ls==0&&le==0)locleaf(k,w,sign,grp); return;}
  int lo=0,hi=ty->m[u];
  if(cond==1&&(u&8))lo=hi; if(cond==2&&(u&8))hi=0; if(cond==3&&!(u&8))hi=0;
  if(hi>ls)hi=ls;
  for(int a=lo;a<=hi;a++){k[u]=a; locrec(u+1,k,ls-a,le-((u&1)?a:0),w*B[ty->m[u]][a],sign,cond,grp);} }
void loc(vector<Blk*>&g){ int s=g[0]->s,e=g[0]->e,mode=g[0]->mode; sz[0]=v-5-s+e;sz[1]=5-e;sz[2]=s-e;sz[3]=e; int k[16];
  for(auto&t:T){ ty=&t; if(t.r==3) locrec(0,k,s,e,1,-g[0]->kappa,0,g); if(t.r==4){ if(mode==0){locrec(0,k,s,e,1,1,1,g);locrec(0,k,s,e,1,1,2,g);} else locrec(0,k,s,e,1,1,3,g);} }
  for(Blk*b:g){ b->den=(long)B[5][e]; b->den*=(long)B[v-5][s-e]; for(int c:b->R)b->den*=sz[c]; } }
// ---- panel
int pm[16],forb[8],piv,RedB,BlueB,sg_n;
void panleaf(ll w,int mj,int ml){ int h=cur->h,s=cur->s,n=1<<ty->r; int fr[16],nf=0,left=s,aj=0,al=0;
  for(int u=0;u<n;u++) if(pm[u]){ if((u&RedB)&&(u&BlueB))return; if(u&RedB){left-=pm[u]; if(u&1)aj+=pm[u]; if(u&2)al+=pm[u];} else if(!(u&BlueB))fr[nf++]=u; }
  if(left<0)return;
  // recursion over free regions, last one determined
  struct R{ static void go(int i,int nf,int*fr,int left,ll w,int aj,int al,int mj,int ml,int h){
    if(i==nf){ if(left==0) add(aj*(1<<h)+mj,al*(1<<h)+ml,sg_n*w); return;}
    int u=fr[i]; for(int a=0;a<=pm[u]&&a<=left;a++) go(i+1,nf,fr,left-a,w*B[pm[u]][a],aj+((u&1)?a:0),al+((u&2)?a:0),mj,ml,h); } };
  R::go(0,nf,fr,left,w,aj,al,mj,ml,h); }
void panrec(int k,ll w,int mj,int ml){ if(k==cur->h){panleaf(w,mj,ml);return;} int n=1<<ty->r;
  for(int u=0;u<n;u++){ if(!pm[u])continue; if(k==piv){ if((u&12)!=12)continue; } else if(u&forb[k])continue;
    ll q=w*pm[u]; pm[u]--; panrec(k+1,q,mj|((u&1)<<k),ml|(((u>>1)&1)<<k)); pm[u]++; } }
void event(){ for(int u=0;u<(1<<ty->r);u++)pm[u]=ty->m[u]; panrec(0,1,0,0); }
void panel(Blk*b){ cur=b; int h=b->h;
  for(auto&t:T){ ty=&t;
    if(t.r==4){ if(t.m[12]+t.m[13]+t.m[14]+t.m[15]!=1)continue; for(int j=0;j<h;j++){piv=j;for(int k=0;k<h;k++)forb[k]=k<j?8:4; RedB=4;BlueB=8;sg_n=1;event();} }
    if(t.r==3){ piv=-1; for(int k=0;k<h;k++)forb[k]=4; RedB=4;BlueB=0;sg_n=1;event(); RedB=0;BlueB=4;event(); }
    if(t.r==2){ piv=-1; for(int k=0;k<h;k++)forb[k]=0; RedB=BlueB=0;sg_n=-1;event(); } }
  b->den=(long)B[v-h][b->s]; for(int i=0;i<h;i++)b->den*=v-i; }
// ---- cov: E of the class polynomial; Q[deg][code base 16]
vector<int> qi[5]; vector<mpz_class> qv; int UU[4]; int ch,cs;
void covrec(int k,ll w){ int r=ty->r,n=1<<r; if(k<ch){ for(int u=0;u<n;u++) if(pm[u]){ ll q=w*pm[u]; pm[u]--; for(int i=0;i<r;i++)if(u>>i&1)UU[i]|=1<<k; covrec(k+1,q); for(int i=0;i<r;i++)UU[i]&=~(1<<k); pm[u]++; } return; }
  for(int bl=0;bl<n;bl++){ int red=0; bool ok=true; for(int u=1;u<n&&ok;u++)if(pm[u]){ if(!(u&bl))red+=pm[u]; else if(u&~bl)ok=false; } if(!ok||red>cs)continue; ll W=w*B[pm[0]][cs-red]; if(!W)continue;
    int code=0; for(int i=0;i<r;i++)code=code*16+UU[i]+((bl>>i&1)<<ch); int z=qi[r][code]; if(z>=0) mpz_addmul_ui(cur->out[ty->slot].get_mpz_t(),qv[z].get_mpz_t(),W); } }
void cov(Blk*b){ cur=b; ch=b->h;cs=b->s; for(auto&t:T){ ty=&t; for(int u=0;u<16;u++)pm[u]=t.m[u]; for(int&x:UU)x=0; covrec(0,1);} b->den=(long)B[v-ch][cs]; for(int i=0;i<ch;i++)b->den*=v-i; }
int main(){ for(int i=0;i<40;i++)for(int j=0;j<40;j++)B[i][j]=j>i?0:(j==0||j==i)?1:B[i-1][j-1]+B[i-1][j];
  int nt,nb; cin>>v>>nslot>>nt; T.resize(nt); for(auto&t:T){cin>>t.r>>t.slot; for(int u=0;u<16;u++)cin>>t.m[u];}
  cin>>nb; vector<Blk> bs(nb);
  for(auto&b:bs){ cin>>b.f; int nk=0,rn; if(b.f=="cov"){ int nq; cin>>b.h>>b.s>>nq; for(int r=0;r<5;r++)qi[r].assign(1<<(4*r),-1); for(int i=0;i<nq;i++){int d,c;mpz_class q;cin>>d>>c>>q;qi[d][c]=qv.size();qv.push_back(q);} b.out.assign(nslot,0); continue; } if(b.f=="loc"){cin>>b.s>>b.e>>b.mode>>b.kappa>>rn;b.R.resize(rn);for(int&x:b.R)cin>>x;nk=1296;} else {cin>>b.h>>b.s;nk=6<<b.h;}
    cin>>b.n; b.idx.assign(nk,-1); for(int i=0;i<b.n;i++){int k;cin>>k; if(k<0||k>=nk||b.idx[k]>=0){fprintf(stderr,"bad key\n");return 1;} b.idx[k]=i;} b.Z.resize(b.n*b.n); for(auto&z:b.Z)cin>>z; b.out.assign(nslot,0); }
  if(!cin)return 2;
  vector<char> done(nb,0);
  for(int i=0;i<nb;i++) if(!done[i]){ if(bs[i].f=="cov"){cov(&bs[i]);continue;} if(bs[i].f=="panel"){panel(&bs[i]);continue;} vector<Blk*>g; for(int j=i;j<nb;j++)if(!done[j]&&bs[j].f=="loc"&&bs[j].s==bs[i].s&&bs[j].e==bs[i].e&&bs[j].mode==bs[i].mode){g.push_back(&bs[j]);done[j]=1;} loc(g); }
  for(auto&b:bs){ cout<<b.den; for(auto&x:b.out)cout<<' '<<x; cout<<'\n'; } }
