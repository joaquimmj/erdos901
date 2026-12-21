// genx n v D w dmin out : rows of the triples LP rooted at a vertex x of maximum degree D, all degrees in [dmin,D], all pairs covered.
// Unknowns: T[m7,m3,m5,m6,xm] = number of ordered triples of edges with these Venn sizes and x in region xm (bit j: x in e_j).
// Every row is sum_{fixed edges} E_{placement}[ product of linear forms ] >= 0, homogeneous (constants sit on lower types).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
using namespace std; typedef array<int,5> Ty; typedef vector<double> V;
int n,v,Dg,w,dmin_; double Cb[40][40],Fa[40]; map<Ty,int> id; vector<Ty> can_; struct O{Ty t;array<int,8> m;int ix;}; vector<O> ot;
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
array<int,8> reg(const Ty&t){array<int,8> m; m[7]=t[0];m[3]=t[1];m[5]=t[2];m[6]=t[3];m[1]=n-t[0]-t[1]-t[2];m[2]=n-t[0]-t[1]-t[3];m[4]=n-t[0]-t[2]-t[3];m[0]=v;for(int i=1;i<8;i++)m[0]-=m[i];return m;}
Ty canon(const Ty&t){auto m=reg(t);Ty b;bool f=0;int p[3]={0,1,2};do{auto P=[&](int k){int r=0;for(int j=0;j<3;j++)if(k>>j&1)r|=1<<p[j];return r;};array<int,8> q;for(int k=0;k<8;k++)q[P(k)]=m[k];Ty c={q[7],q[3],q[5],q[6],P(t[4])};if(!f||c<b){b=c;f=1;}}while(next_permutation(p,p+3));return b;}
struct Fam{int U,M;bool xr;}; // points of the edge lie in cells U, marks M are in the edge, x is in the edge
struct Cfg{int nf,C;int tg[4][6];int xs,xc;double tot;};
FILE*out;FILE*tagf;long nrow=0;
double tab(int R,const int*sz,const int*al,int cN,const int*tg,int c){ if(c==cN){for(int r=0;r<R;r++)if(sz[r])return 0;return 1;}
  double s=0; int k[4]={0,0,0,0},z[4]; int need=tg[c];
  int mx[4]; for(int r=0;r<4;r++)mx[r]=(r<R&&(al[r]>>c&1))?min(sz[r],need):0;
  for(k[0]=0;k[0]<=mx[0];k[0]++)for(k[1]=0;k[1]<=mx[1]&&k[0]+k[1]<=need;k[1]++)for(k[2]=0;k[2]<=mx[2]&&k[0]+k[1]+k[2]<=need;k[2]++){k[3]=need-k[0]-k[1]-k[2];if(k[3]>mx[3])continue;double p=1;for(int r=0;r<R;r++){p*=Cb[sz[r]][k[r]];z[r]=sz[r]-k[r];} s+=p*tab(R,z,al,cN,tg,c+1);} return s;}
void fin(Cfg&g){g.tot=1;for(int s=0;s<(1<<g.nf);s++){int m=0;for(int c=0;c<g.C;c++)m+=g.tg[s][c];g.tot*=Fa[m];for(int c=0;c<g.C;c++)g.tot/=Fa[g.tg[s][c]];}}
double cnt(const Cfg&g,const O&o,const Fam*F){ int nf=g.nf,fr=3-nf,all=(1<<g.C)-1,xm=o.t[4]; if((xm&((1<<nf)-1))!=g.xs)return 0;
  for(int j=0;j<fr;j++){if(xm>>(nf+j)&1){if(!(F[j].U>>g.xc&1))return 0;}else if(F[j].xr)return 0;}
  auto m=o.m;m[xm]--;double r=1;for(int s=0;s<(1<<nf);s++){int sz[4],al[4],sum=0,tt=0;for(int h=0;h<(1<<fr);h++){sz[h]=m[s|(h<<nf)];sum+=sz[h];al[h]=all;for(int j=0;j<fr;j++)al[h]&=(h>>j&1)?F[j].U:(all&~F[j].M);if(sz[h]&&!al[h])return 0;}for(int c=0;c<g.C;c++)tt+=g.tg[s][c];if(sum!=tt)return 0;double q=tab(1<<fr,sz,al,g.C,g.tg[s],0);if(q==0)return 0;r*=q;}return r;}
int ixs(int i,int xs){Ty t={i,0,0,n-i,xs==3?7:xs==1?1:xs==2?6:0};auto m=reg(t);if(m[t[4]]<=0)return -1;auto q=id.find(canon(t));return q==id.end()?-1:q->second;} // pair (e1,e2=e3)
typedef vector<pair<double,Fam>> Lin; // linear form in one edge, plus constant
struct LF{Lin l;double c;};
void emit(const string&tag,const V&r){double m=0;for(double x:r)m=max(m,fabs(x));if(m<1e-14)return;fwrite(r.data(),8,r.size(),out);fprintf(tagf,"%s\n",tag.c_str());nrow++;}
void row2(const Cfg&g,int i,const LF&A,const string&tag){V r(can_.size(),0.); for(auto&o:ot){if(o.t[0]+o.t[1]!=i)continue;double x=0;for(auto&p:A.l)x+=p.first*cnt(g,o,&p.second);if(x)r[o.ix]+=x/g.tot;} int q=ixs(i,g.xs);if(q<0)return;r[q]+=A.c;emit(tag,r);}
V prod(const Cfg&g,const Lin&A,const Lin&B){V r(can_.size(),0.);for(auto&o:ot){double x=0;for(auto&p:A)for(auto&q:B){Fam F[2]={p.second,q.second};x+=p.first*q.first*cnt(g,o,F);}if(x)r[o.ix]+=x/g.tot;}return r;}
void lin(V&r,double k,const Cfg&g,const Lin&A){ // pair terms: triples with e3=e2
  Fam any={(1<<g.C)-1,0,false}; for(auto&o:ot){auto&m=o.m;if(m[2]||m[4]||m[3]||m[5])continue;double x=0;for(auto&p:A){Fam F[2]={p.second,any};x+=p.first*cnt(g,o,F);}if(x)r[o.ix]+=k*x/g.tot;}}
int one(int xs){Ty t={n,0,0,0,xs?7:0};return id[canon(t)];}
void row1(const Cfg&g,const LF&A,const LF&B,const string&tag){V r=prod(g,A.l,B.l);lin(r,B.c,g,A.l);lin(r,A.c,g,B.l);r[one(g.xs)]+=A.c*B.c;emit(tag,r);}
string J(const vector<int>&a){string s;for(size_t i=0;i<a.size();i++)s+=(i?",":"")+to_string(a[i]);return s;}
int main(int ac,char**av){n=atoi(av[1]);v=atoi(av[2]);Dg=atoi(av[3]);w=atoi(av[4]);dmin_=atoi(av[5]);string fn=av[6];out=fopen((fn+".bin").c_str(),"wb");tagf=fopen((fn+".tag").c_str(),"w");
  Fa[0]=1;for(int i=1;i<40;i++)Fa[i]=Fa[i-1]*i;for(int i=0;i<40;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)for(int c=0;c<=n;c++)for(int d=0;d<=n;d++){Ty t={a,b,c,d,0};auto m=reg(t);if(*min_element(m.begin(),m.end())<0)continue;for(int x=0;x<8;x++)if(m[x]>0){t[4]=x;Ty q=canon(t);if(!id.count(q)){int k=id.size();id[q]=k;can_.push_back(q);}ot.push_back({t,m,id[q]});}}
  FILE*ty=fopen((fn+".ty").c_str(),"w");for(auto&t:can_)fprintf(ty,"%d %d %d %d %d\n",t[0],t[1],t[2],t[3],t[4]);fclose(ty);
  int lo=max(1,v/2-w); auto okS=[&](int s){return s>=lo&&s<=v-lo;}; int i0=max(0,2*n-v);
  auto mono=[&](int inS,int all){return LF{{{1.,{inS,0,false}},{1.,{all&~inS,0,false}}},-1.};};
  // --- two fixed edges
  for(int i=i0;i<=n;i++)for(int xs:{0,1,3}){int sz[4]={v-2*n+i,n-i,n-i,i};if(sz[xs]<=0)continue;sz[xs]--;
    // P: x_e x_e' (f(S)-1), cells 0:out 1:S, x in S
    for(int a=0;a<=sz[0];a++)for(int b=0;b<=sz[1];b++)for(int c=0;c<=sz[2];c++)for(int d=0;d<=sz[3];d++){if(!okS(a+b+c+d+1))continue;if(xs!=1&&b<c)continue;Cfg g;g.nf=2;g.C=2;int k[4]={a,b,c,d};for(int s=0;s<4;s++){g.tg[s][1]=k[s];g.tg[s][0]=sz[s]-k[s];}g.xs=xs;g.xc=1;fin(g);row2(g,i,mono(2,3),"P:"+J({i,xs,a,b,c,d}));}
    // Z: marks. cells 0 rest, 1 w, 2 w'
    for(int s1=0;s1<4;s1++){if(sz[s1]<=0)continue;Cfg g;g.nf=2;g.C=2;for(int s=0;s<4;s++){g.tg[s][1]=s==s1;g.tg[s][0]=sz[s]-(s==s1);}g.xs=xs;g.xc=0;fin(g);
      row2(g,i,LF{{{1.,{3,2,true}}},-1.},"ZX:"+J({i,xs,s1}));row2(g,i,LF{{{1.,{3,2,false}}},-(double)dmin_},"ZL:"+J({i,xs,s1}));row2(g,i,LF{{{-1.,{3,2,false}}},(double)Dg},"ZU:"+J({i,xs,s1}));
      for(int s2=s1;s2<4;s2++){if(sz[s2]-(s1==s2)<=0)continue;Cfg h;h.nf=2;h.C=3;for(int s=0;s<4;s++){h.tg[s][1]=s==s1;h.tg[s][2]=s==s2;h.tg[s][0]=sz[s]-(s==s1)-(s==s2);}h.xs=xs;h.xc=0;fin(h);row2(h,i,LF{{{1.,{7,6,false}}},-1.},"ZW:"+J({i,xs,s1,s2}));}}}
  // --- one fixed edge
  for(int xs=0;xs<2;xs++){int in=n-xs,ou=v-n-(1-xs);
    // Q: (f(S)-1)(f(S')-1); cells 2s+t, x in cell 3
    for(int q0=0;q0<v;q0++)for(int q1=0;q0+q1<v;q1++)for(int q2=0;q2<=q1&&q0+q1+q2<v;q2++){int q3=v-1-q0-q1-q2;if(!okS(q2+q3+1)||!okS(q1+q3+1))continue;int q[4]={q0,q1,q2,q3};
      for(int p0=0;p0<=in&&p0<=q0;p0++)for(int p1=0;p0+p1<=in&&p1<=q1;p1++)for(int p2=0;p0+p1+p2<=in&&p2<=q2;p2++){int p3=in-p0-p1-p2;if(p3>q3)continue;int p[4]={p0,p1,p2,p3};if(q1==q2&&p1<p2)continue;
        Cfg g;g.nf=1;g.C=4;for(int c=0;c<4;c++){g.tg[1][c]=p[c];g.tg[0][c]=q[c]-p[c];}g.xs=xs;g.xc=3;fin(g);string t=J({xs,p0,p1,p2,p3,q0,q1,q2,q3});
        if(q1||q2)row1(g,mono(12,15),mono(10,15),"Q:"+t);
        else {V sv=prod(g,mono(12,15).l,mono(12,15).l);for(int k=1;k<=4;k++){V r=sv;lin(r,-(2*k+1),g,mono(12,15).l);r[one(xs)]+=k*(k+1);emit("I"+to_string(k)+":"+t,r);}}}}
    // forms on marks: kind 0: codeg(x,m)-1, 1: deg(m)-dmin, 2: D-deg(m) ; pairs of marks 3: codeg(m,m')-1
    auto form=[&](int k,int c1,int c2,int all){int M=(1<<c1)|(k==3?1<<c2:0);Fam f={all,M,k==0};if(k==2)return LF{{{-1.,f}},(double)Dg};return LF{{{1.,f}},k==1?-(double)dmin_:-1.};};
    // ZS: Z_A (f(S)-1): cells 0 out,1 S, marks 2 (,3); marks inside S or not -> U sets
    for(int k=0;k<4;k++)for(int e1=0;e1<2;e1++)for(int s1=0;s1<2;s1++)for(int e2=0;e2<(k==3?2:1);e2++)for(int s2=0;s2<(k==3?2:1);s2++){if(k==3&&2*e1+s1<2*e2+s2)continue;int mi=e1+(k==3?e2:0),mo=(1-e1)+(k==3?1-e2:0);
      for(int a=0;a<=in-mi;a++)for(int b=0;b<=ou-mo;b++){if(!okS(a+b+1+s1+(k==3?s2:0)))continue;Cfg g;g.nf=1;g.C=k==3?4:3;g.tg[1][0]=in-mi-a;g.tg[1][1]=a;g.tg[0][0]=ou-mo-b;g.tg[0][1]=b;g.tg[1][2]=e1;g.tg[0][2]=1-e1;if(k==3){g.tg[1][3]=e2;g.tg[0][3]=1-e2;}g.xs=xs;g.xc=1;fin(g);
        int all=(1<<g.C)-1,S=2|(s1?4:0)|(k==3&&s2?8:0);row1(g,form(k,2,3,all),mono(S,all),"S"+to_string(k)+":"+J({xs,e1,s1,e2,s2,a,b}));}}
    // ZZ: products of two mark forms, marks A (cells 1,2) and B (cells 3,4 or shared)
    for(int k=0;k<4;k++)for(int l=k;l<4;l++){int na=k==3?2:1,nb=l==3?2:1;for(int sh=0;sh<=min(na,nb);sh++){int tm=na+nb-sh;for(int me=0;me<(1<<tm);me++){int ia=__builtin_popcount(me);if(ia>in||tm-ia>ou)continue;Cfg g;g.nf=1;g.C=1+tm;g.tg[1][0]=in-ia;g.tg[0][0]=ou-tm+ia;for(int j=0;j<tm;j++){g.tg[1][1+j]=me>>j&1;g.tg[0][1+j]=1-(me>>j&1);}g.xs=xs;g.xc=0;fin(g);int all=(1<<g.C)-1;
        int b1=1+na-sh; LF A=form(k,1,2,all),B=form(l,b1,b1+1,all);string t=J({k,l,sh,me,xs});
        bool same=(k==l&&sh==na); if(!same)row1(g,A,B,"Y:"+t); else if(k!=2){Lin L=A.l;V sv=prod(g,L,L);int c0=k==1?dmin_:1;for(int q=c0;q<=(k==1?Dg-1:c0+4);q++){V r=sv;lin(r,-(2*q+1),g,L);r[one(xs)]+=q*(q+1);emit("J"+to_string(q)+":"+t,r);}}}}}}
  fclose(out);fclose(tagf);printf("%zu types, %ld rows\n",can_.size(),nrow);}
