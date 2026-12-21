// Moment tensors for ordered tuples of DISTINCT n-sets on v points (n = 5).  Own implementation.
//   gen types  v out                      : ordered patterns of k = 1..4 distinct edges, canonical 4-types, marginal maps
//   gen rows   v out R C sizes specs      : for every placement class (key) and pattern, number of class assignments
//   gen block  v out R C sizes specs reps : same, but split by the occupancies (a,b) of two tracked edges
// Points are split into C classes of prescribed sizes ("7,7;6,8" = list of orbits).  The first R edges are roots, then (block) two
// tracked edges, then one edge per spec.  spec "m1","m2","m3": edge monochromatic for the cut given by class bit 0, bit 1, both;
// "c1","c2": edge contains every point of class bit 0 (bit 1); "a1","a2": edge avoids them; tokens may be joined, "m1+c2".  specs = "-" for none.
//   gen flag2  v out C sizes              : tensors for the vector of numbers of (unordered) pairs of edges, by position in the classes
// key = number of points of each class in each nonempty root region.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
using namespace std;
typedef array<signed char,16> Ty; const int n=5; int v; double Cb[64][64],F[64];
Ty perm4(const Ty&t,const int*p,int k){ Ty u; u.fill(0); for(int m=1;m<(1<<k);m++){int q=0; for(int i=0;i<k;i++)if(m>>i&1)q|=1<<p[i]; u[q]=t[m];} return u; }
Ty can(const Ty&t){ int p[4]={0,1,2,3}; Ty b=t; do{Ty u=perm4(t,p,4); if(u>b)b=u;}while(next_permutation(p,p+4)); return b; }
vector<Ty> L[5]; map<Ty,int> tid; vector<int> id4; vector<double> w4; int T;
void enumTypes(){ Ty z; z.fill(0); z[1]=n; L[1]={z}; L[0].push_back(Ty()); L[0][0].fill(0);
  for(int e=1;e<4;e++){ int R=1<<e; for(auto&t:L[e]){ int used=0; for(int q=1;q<R;q++)used+=t[q];
      auto rec=[&](auto&&self,int q,int left,Ty u)->void{ if(q==R){ if(used+left>v)return; u[R]=left; // distinctness
            for(int i=0;i<e;i++){int s=0; for(int m=0;m<2*R;m++)if((m>>i&1)&&(m>>e&1))s+=u[m]; if(s==n)return;} L[e+1].push_back(u); return; }
          for(int k=0;k<=min<int>(left,t[q]);k++){Ty w=u; w[q]=t[q]-k; w[q|R]=k; self(self,q+1,left-k,w);} }; rec(rec,1,n,t); } }
  map<Ty,int> orb; for(auto&t:L[4]) orb[can(t)]++; T=0; for(auto&x:orb) tid[x.first]=T++; for(auto&t:L[4]){Ty c=can(t); id4.push_back(tid[c]); w4.push_back(1.0/orb[c]);} }
int R0,C,ns; typedef array<int,8> Sz; vector<Sz> sizes; struct Tok{char k;int m;}; typedef vector<Tok> Spec; vector<Spec> sp; bool block; vector<array<int,4>> reps;
struct Blk{ vector<vector<double>> d; }; int ncol; int occ[1296*2]; vector<array<int,4>> occl;
typedef array<signed char,40> Key; map<Key,int> kid; vector<Key> keys; vector<vector<double>> rowsv; vector<vector<vector<double>>> blk; // blk[key][rep][packed*ncol]
int npk,no; double fall[32][32];
double hahn(int d,int x,int y,int t,int r){ if(r==0)return 1; if(d<2*r)return 0; double S=0; for(int a=0;a<=r;a++){ if(t<0)return 0; double z=Cb[r][a]*fall[t][a]*fall[max(0,d-x-y+t)][a]*fall[x-t][r-a]*fall[y-t][r-a]; S+=((r-a)&1)?-z:z; } return S; }
int k,NR; bool f2=false; int rq[16][8]; map<array<signed char,12>,int> fid; vector<array<signed char,12>> flist; int cnt[8][8],cx[8][8],cy[8][8],ct[8][8],used[8]; int allow[16]; const Ty*cur; int col; double cw; int g0;
int flag(int e,int f){ int t[3][4]={{0}}; for(int q=1;q<(1<<k);q++){ int a=q>>e&1,b=q>>f&1; if(!a&&!b)continue; int i=a&&b?0:a?1:2; for(int c=0;c<C;c++)t[i][c]+=rq[q][c]; } array<signed char,12> x,y; for(int c=0;c<4;c++){x[c]=y[c]=t[0][c]; x[4+c]=y[8+c]=t[1][c]; x[8+c]=y[4+c]=t[2][c];} if(y>x)x=y; auto it=fid.find(x); if(it!=fid.end())return it->second; int z=flist.size(); fid[x]=z; flist.push_back(x); return z; }
map<array<int,3>,vector<double>> fl2; // (orbit, b, a) -> columns
void leaf(double w){ if(f2){ for(int o=0;o<(int)sizes.size();o++){ double z=w; int left=g0; bool ok=true; for(int c=0;c<C&&ok;c++){ int r=sizes[o][c]-used[c]; if(r<0)ok=false; else {z*=Cb[left][r]; left-=r;} } if(!ok)continue; int a=flag(0,1),b=k==4?flag(2,3):k==3?flag(0,2):a; if(a>b)swap(a,b); auto&V=fl2[{o,b,a}]; if(V.empty())V.assign(ncol,0.); V[col]+=z*cw*(a==b?1:0.5); } return; }
  for(int o=0;o<(int)sizes.size();o++){ double z=w; int left=g0; bool ok=true; for(int c=0;c<C&&ok;c++){ int r=sizes[o][c]-used[c]; if(r<0||(r&&!(allow[0]>>c&1)))ok=false; else {z*=Cb[left][r]; left-=r;} } if(!ok)continue;
    Key key; key.fill(0); key[0]=o; int h=1; for(int r=1;r<NR;r++)for(int c=0;c<C;c++)key[h++]=cnt[r][c];
    auto it=kid.find(key); int kk; if(it==kid.end()){kk=keys.size(); kid[key]=kk; keys.push_back(key); if(block)blk.push_back(vector<vector<double>>(reps.size())); else rowsv.push_back(vector<double>(ncol,0.));} else kk=it->second;
    if(!block){ rowsv[kk][col]+=z*cw; continue; }
    int a=0,b=0,f=1; int nc=NR*C; int d[4]; int X[4],Y[4],TT[4]; for(int r=0;r<NR;r++)for(int c=0;c<C;c++){ int j=r*C+c; X[j]=cx[r][c];Y[j]=cy[r][c];TT[j]=ct[r][c]; d[j]=cnt[r][c]; if(r==0){ d[j]=sizes[o][c]; for(int q=1;q<NR;q++)d[j]-=cnt[q][c]; } a+=f*X[j]; b+=f*Y[j]; f*=6; }
    a=occ[a]; b=occ[b]; if(a>b)swap(a,b); long ix=(long)(b*(b+1)/2+a); double ww=z*cw*(a==b?1:0.5);
    for(size_t r=0;r<reps.size();r++){ double u=ww; for(int j=0;j<nc&&u;j++)u*=hahn(d[j],X[j],Y[j],TT[j],reps[r][j]); if(!u)continue; auto&B=blk[kk][r]; if(B.empty())B.assign((size_t)npk*ncol,0.); B[ix*ncol+col]+=u; } } }
void rec(int q,int c,int left,double w){ // region q, class c, left points of the region
  if(q==(1<<k)){ leaf(w); return; } int g=(*cur)[q]; int r=q&(NR-1); bool ex=block&&(q>>R0&1),ey=block&&(q>>(R0+1)&1);
  auto put=[&](int c,int x){ used[c]+=x; rq[q][c]+=x; cnt[r][c]+=x; if(ex)cx[r][c]+=x; if(ey)cy[r][c]+=x; if(ex&&ey)ct[r][c]+=x; };
  auto next=[&](double w){ int nq=q+1; rec(nq,0,nq<(1<<k)?(*cur)[nq]:0,w); };
  if(g==0){ next(w); return; }
  if(c==C-1){ if(left&&!(allow[q]>>c&1))return; put(c,left); next(w); put(c,-left); return; }
  int mx=(allow[q]>>c&1)?left:0; for(int x=0;x<=mx;x++){ put(c,x); rec(q,c+1,left-x,w*Cb[left][x]); put(c,-x); } }
// rows mode, faster: dynamic programming over the regions; state = points used per class (5 bits each) and, above, root counts per class
typedef unsigned __int128 K128; struct HT{ vector<K128> k; vector<double> w; vector<int> t; size_t m; void init(size_t c){ m=16; while(m<2*c)m*=2; t.assign(m,-1); k.clear(); w.clear(); }
  void add(K128 x,double z){ if(2*(k.size()+1)>m){ vector<K128> kk; vector<double> ww; kk.swap(k); ww.swap(w); m*=2; t.assign(m,-1); for(size_t i=0;i<kk.size();i++)ins(kk[i],ww[i]); } ins(x,z); }
  void ins(K128 x,double z){ size_t h=((unsigned long)(x^(x>>61))*0x9E3779B97F4A7C15ull)>>20; for(h&=m-1;t[h]>=0;h=(h+1)&(m-1)) if(k[t[h]]==x){w[t[h]]+=z; return;} t[h]=k.size(); k.push_back(x); w.push_back(z); } };
int mxs[8]; bool fits(K128 u){ for(int c=0;c<C;c++)if((int)(u>>(5*c)&31)>mxs[c])return false; return true; }
void dp(){ static HT a,b; a.init(8); a.add(0,1); int rt[8]={0}; for(int i=1;i<NR;i++)rt[i]=(i-1)*C*3; int base=5*C; // root counts <= 5 fit in 3 bits
  for(int q=(1<<k)-1;q>0;q--){ int g=(*cur)[q]; if(!g)continue; int r=q&(NR-1); vector<pair<K128,double>> op; auto rc=[&](auto&&self,int c,int left,K128 d,double w)->void{ if(c==C){ if(!left)op.push_back({d,w}); return; } int m=(allow[q]>>c&1)?left:0; for(int x=0;x<=m;x++)self(self,c+1,left-x,d+((K128)x<<(5*c))+(r?(K128)x<<(base+rt[r]+3*c):(K128)0),w*Cb[left][x]); }; rc(rc,0,g,0,1.0);
    b.init(a.k.size()*2); for(size_t i=0;i<a.k.size();i++)for(auto&o:op){ K128 u=a.k[i]+o.first; if(fits(u))b.add(u,a.w[i]*o.second); } swap(a,b); if(a.k.empty())return; }
  for(size_t i=0;i<a.k.size();i++){ K128 u=a.k[i]; for(int o=0;o<(int)sizes.size();o++){ double z=a.w[i]; int left=g0; bool ok=true; for(int c=0;c<C;c++){ int x=sizes[o][c]-(int)(u>>(5*c)&31); if(x<0||(x&&!(allow[0]>>c&1))){ok=false;break;} z*=Cb[left][x]; left-=x; } if(!ok)continue;
      Key key; key.fill(0); key[0]=o; int h=1; for(int r=1;r<NR;r++)for(int c=0;c<C;c++)key[h++]=(int)(u>>(base+rt[r]+3*c)&7); auto it=kid.find(key); int kk; if(it==kid.end()){kk=keys.size(); kid[key]=kk; keys.push_back(key); rowsv.push_back(vector<double>(ncol,0.));} else kk=it->second; rowsv[kk][col]+=z*cw; } } }
int main(int ac,char**av){ string cmd=av[1]; v=atoi(av[2]); string out=av[3]; F[0]=1; for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<64;j++)Cb[i][j]=j>i?0:(j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1);
  for(int i=0;i<32;i++){fall[i][0]=1; for(int j=1;j<32;j++)fall[i][j]=fall[i][j-1]*max(0,i-j+1);} enumTypes();
  if(cmd=="types"){ FILE*f=fopen(out.c_str(),"w"); fprintf(f,"%d\n",T); for(auto&x:tid){for(int q=1;q<16;q++)fprintf(f,"%d ",x.first[q]); fputc('\n',f);} 
    for(int j=1;j<4;j++){ map<Ty,int> ix; for(size_t i=0;i<L[j].size();i++)ix[L[j][i]]=i; map<pair<int,int>,double> M; for(size_t i=0;i<L[4].size();i++){Ty u; u.fill(0); for(int q=1;q<16;q++)u[q&((1<<j)-1)]+=L[4][i][q]; u[0]=0; M[{ix.at(u),id4[i]}]+=w4[i];}
      fprintf(f,"L %d %zu %zu\n",j,L[j].size(),M.size()); for(auto&t:L[j]){for(int q=1;q<(1<<j);q++)fprintf(f,"%d ",t[q]); fputc('\n',f);} for(auto&x:M)fprintf(f,"%d %d %.17g\n",x.first.first,x.first.second,x.second); } fprintf(f,"L4 %zu\n",L[4].size()); for(size_t i=0;i<L[4].size();i++){for(int q=1;q<16;q++)fprintf(f,"%d ",L[4][i][q]); fprintf(f,"%d %.17g\n",id4[i],w4[i]);} fclose(f); return 0; }
  if(cmd=="flag2"){ f2=true; R0=0;NR=1; C=atoi(av[4]); { char*s=strdup(av[5]); for(char*p=strtok(s,";");p;p=strtok(0,";")){Sz a; a.fill(0); int i=0; for(char*q=p;*q;){a[i++]=strtol(q,&q,10); if(*q==',')q++;} sizes.push_back(a);} } for(int q=0;q<16;q++)allow[q]=(1<<C)-1;
    for(k=2;k<=4;k++){ fl2.clear(); ncol=k==4?T:L[k].size(); for(size_t i=0;i<L[k].size();i++){ cur=&L[k][i]; col=k==4?id4[i]:i; cw=k==4?w4[i]:1; g0=v; for(int q=1;q<(1<<k);q++)g0-=(*cur)[q]; rec(1,0,(*cur)[1],1.0); }
      FILE*f=fopen((out+"."+to_string(k)+".txt").c_str(),"w"),*g=fopen((out+"."+to_string(k)+".bin").c_str(),"wb"); fprintf(f,"%zu %d\n",fl2.size(),ncol); for(auto&x:fl2){fprintf(f,"%d %d %d\n",x.first[0],x.first[2],x.first[1]); fwrite(x.second.data(),8,ncol,g);} fclose(f);fclose(g); }
    FILE*f=fopen((out+".flags").c_str(),"w"); for(auto&x:flist){for(int i=0;i<12;i++)fprintf(f,"%d ",x[i]); fputc('\n',f);} fclose(f); return 0; }
  block=cmd=="block"; R0=atoi(av[4]); C=atoi(av[5]); NR=1<<R0; { char*s=strdup(av[6]); for(char*p=strtok(s,";");p;p=strtok(0,";")){Sz a; a.fill(0); int i=0; for(char*q=p;*q;){a[i++]=strtol(q,&q,10); if(*q==',')q++;} sizes.push_back(a);} }
  { string s=av[7]; if(s!="-"){ size_t p=0; sp.push_back(Spec()); while(p<s.size()){ if(p&&s[p-1]==',')sp.push_back(Spec()); sp.back().push_back({s[p],s[p+1]-'0'}); p+=3; } } }
  if(block){ char*s=strdup(av[8]); for(char*p=strtok(s,";");p;p=strtok(0,";")){array<int,4> a={0,0,0,0}; for(int i=0;p[i]&&i<4;i++)a[i]=p[i]-'0'; reps.push_back(a);} }
  int nc=NR*C; if(block){ memset(occ,-1,sizeof occ); int lim=1; for(int i=0;i<nc;i++)lim*=6; for(int x=0;x<lim;x++){int s=0,y=x; array<int,4> a={0,0,0,0}; for(int i=0;i<nc;i++){a[i]=y%6; s+=a[i]; y/=6;} if(s==n){occ[x]=occl.size(); occl.push_back(a);} } no=occl.size(); npk=no*(no+1)/2; }
  for(int c=0;c<8;c++){mxs[c]=0; for(auto&z:sizes)mxs[c]=max(mxs[c],(int)z[c]);}
  k=R0+(block?2:0)+sp.size(); ncol=k==4?T:L[k].size(); int first=R0+(block?2:0);
  for(size_t i=0;i<L[k].size();i++){ cur=&L[k][i]; col=k==4?id4[i]:i; cw=k==4?w4[i]:1; g0=v; for(int q=1;q<(1<<k);q++)g0-=(*cur)[q];
    vector<vector<pair<int,int>>> op; // per spec: list of (allowed inside, allowed outside)
    int all=(1<<C)-1; for(auto&S:sp){ vector<pair<int,int>> o={{all,all}}; for(auto&s:S){ vector<pair<int,int>> z; int B=0; for(int c=0;c<C;c++)if(!(c&s.m))B|=1<<c;
        if(s.k=='m'){ for(int sd=0;sd<8;sd++){ if((sd&~s.m))continue; int A=0; for(int c=0;c<C;c++)if((c&s.m)==sd)A|=1<<c; for(auto&q:o)z.push_back({q.first&A,q.second}); } }
        else for(auto&q:o)z.push_back(s.k=='c'?make_pair(q.first,q.second&B):make_pair(q.first&B,q.second)); o=z; } op.push_back(o); }
    vector<int> ch(sp.size(),0); while(1){ for(int q=0;q<(1<<k);q++){ int A=all; for(size_t j=0;j<sp.size();j++)A&=(q>>(first+j)&1)?op[j][ch[j]].first:op[j][ch[j]].second; allow[q]=A; }
      if(!block&&5*C+3*C*(NR-1)<=128)dp(); else rec(1,0,(*cur)[1],1.0); size_t j=0; while(j<sp.size()&&++ch[j]==(int)op[j].size())ch[j++]=0; if(j==sp.size())break; } }
  FILE*f=fopen((out+".txt").c_str(),"w"),*g=fopen((out+".bin").c_str(),"wb"); fprintf(f,"%d %zu %d %d\n",k,keys.size(),ncol,no); if(block)for(auto&a:occl)fprintf(f,"%d %d %d %d\n",a[0],a[1],a[2],a[3]);
  for(size_t i=0;i<keys.size();i++){ fprintf(f,"%d",keys[i][0]); for(int h=1;h<1+(NR-1)*C;h++)fprintf(f," %d",keys[i][h]); if(block){ fprintf(f," |"); for(size_t r=0;r<reps.size();r++)fprintf(f," %d",blk[i][r].empty()?0:1);} fputc('\n',f);
    if(block){for(auto&B:blk[i])if(!B.empty())fwrite(B.data(),8,B.size(),g);} else fwrite(rowsv[i].data(),8,ncol,g); }
  fclose(f);fclose(g); }
