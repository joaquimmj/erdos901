// Moment tables of the greedy colouring order, for one or two roots at FIXED positions, the other W vertices in random order.
// usage: tab types.txt out n v nr px [py]      (types.txt: N then one line per ordered type: id m1 m2 m3 a b c d)
//  m_j = root mask of edge j ; a,b,c,d = |123|,|12|,|13|,|23| (exact) among the W = v-nr other vertices.
// Classes: positions i<q<r of the first three vertices of the blue edge g.  Kinds of edges:
//  G: first three vertices are i,q,r ; A: last at i ; B: first at i ; L: last at q, avoids i ; M: last at r, avoids i and q.
// Output 1 (out.phi): for each class (i,q,r), 15 monomials 1,a,b,l,m,aa,ab,al,am,bb,bl,bm,ll,lm,mm summed over g : N doubles each.
// Output 2 (out.psi): for each position i, 10 monomials a^p b^q (order of MON) : N doubles each.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <map>
using namespace std;
int n,v,nr,W,rp[2]; double Cb[64][64],F[64];
struct Ty{int id,m[3],a,b,c,d; double tot; bool d23,d12;}; vector<Ty> T; int N;
inline double C(int a,int b){return (a<0||b<0||b>a)?0:Cb[a][b];}
static int pc(int m){return __builtin_popcount(m);}
// zone masks and special point rules per kind: must = bitmask over specials, may = bitmask
struct Kind{int zones,must,may;};
static double dist(const int*reg,const int*al,int r,int*z){ // distribute regions r..7 over zones with capacities z
  while(r<8&&!reg[r])r++; if(r==8)return 1; int A=al[r]; if(!A)return 0; int k=reg[r];
  int zs[4],nz=0; for(int j=0;j<4;j++)if(A>>j&1)zs[nz++]=j;
  double tot=0;
  if(nz==1){ int j=zs[0]; if(z[j]<k)return 0; double w=C(z[j],k); z[j]-=k; tot=w*dist(reg,al,r+1,z); z[j]+=k; return tot; }
  if(nz==2){ int j=zs[0],l=zs[1]; for(int u=0;u<=k;u++){ if(u>z[j]||k-u>z[l])continue; double w=C(z[j],u)*C(z[l],k-u); z[j]-=u;z[l]-=k-u; tot+=w*dist(reg,al,r+1,z); z[j]+=u;z[l]+=k-u; } return tot; }
  int j=zs[0],l=zs[1],h=zs[2]; for(int u=0;u<=k;u++)for(int x=0;u+x<=k;x++){ int y=k-u-x; if(u>z[j]||x>z[l]||y>z[h])continue; double w=C(z[j],u)*C(z[l],x)*C(z[h],y); z[j]-=u;z[l]-=x;z[h]-=y; tot+=w*dist(reg,al,r+1,z); z[j]+=u;z[l]+=x;z[h]+=y; } return tot; }
static double ways(const Kind*K,const Ty&t,const int*sp,int ns){ // sp: special positions increasing
  int reg[8]={0,0,0,0,0,0,0,0}; reg[7]=t.a; reg[6]=t.b; reg[5]=t.c; reg[3]=t.d; for(int j=0;j<3;j++)reg[4>>j]=n-pc(t.m[j])-t.a-(j==0?t.b+t.c:j==1?t.b+t.d:t.c+t.d);
  int z[4],prev=-1; for(int s=0;s<=ns;s++){int hi=s<ns?sp[s]:v; z[s]=hi-prev-1; prev=hi;} int rs[2]={-1,-1};
  for(int r=0;r<nr;r++){ int p=rp[r],e=0; for(int j=0;j<3;j++)if(t.m[j]>>r&1)e|=4>>j; int s=0; while(s<ns&&sp[s]<p)s++; if(s<ns&&sp[s]==p){rs[r]=s; for(int j=0;j<3;j++){int in=(e&(4>>j))!=0; if(in&&!((K[j].must|K[j].may)>>s&1))return 0; if(!in&&(K[j].must>>s&1))return 0;} }
    else { z[s]--; for(int j=0;j<3;j++)if((e&(4>>j))&&!(K[j].zones>>s&1))return 0; } }
  int al[8]; for(int q=1;q<8;q++){al[q]=15; for(int j=0;j<3;j++)if(q&(4>>j))al[q]&=K[j].zones;}
  int free[3],nf=0,must[3],may[3]; for(int s=0;s<ns;s++){ if(rs[0]==s||rs[1]==s)continue; int mu=0,ma=0; for(int j=0;j<3;j++){if(K[j].must>>s&1)mu|=4>>j; if(K[j].may>>s&1)ma|=4>>j;} must[nf]=mu;may[nf]=ma;free[nf++]=s; }
  double tot=0; int ch[3]={0,0,0}; // enumerate subsets of may for each free special
  int sub[3][8],c[3]={1,1,1}; for(int f=0;f<nf;f++){c[f]=0; for(int x=0;x<8;x++)if(!(x&~may[f]))sub[f][c[f]++]=must[f]|x;}
  for(ch[0]=0;ch[0]<c[0];ch[0]++)for(ch[1]=0;ch[1]<c[1];ch[1]++)for(ch[2]=0;ch[2]<c[2];ch[2]++){ int R[8]; memcpy(R,reg,sizeof R); bool ok=true; for(int f=0;f<nf&&ok;f++){ int q=sub[f][ch[f]]; if(!q){ok=false;break;} if(--R[q]<0)ok=false; } if(!ok)continue; tot+=dist(R,al,1,z); }
  return tot; }
int main(int ac,char**av){ FILE*f=fopen(av[1],"r"); string o=av[2]; n=atoi(av[3]);v=atoi(av[4]);nr=atoi(av[5]); for(int r=0;r<nr;r++)rp[r]=atoi(av[6+r]); W=v-nr;
  F[0]=1;for(int i=1;i<64;i++)F[i]=F[i-1]*i; for(int i=0;i<64;i++)for(int j=0;j<=i;j++)Cb[i][j]=j&&j<i?Cb[i-1][j-1]+Cb[i-1][j]:1;
  if(fscanf(f,"%d",&N)!=1)return 1; Ty t; while(fscanf(f,"%d %d %d %d %d %d %d %d",&t.id,t.m,t.m+1,t.m+2,&t.a,&t.b,&t.c,&t.d)==8){ int n1=n-pc(t.m[0]),n2=n-pc(t.m[1]),n3=n-pc(t.m[2]); int o1=n1-t.a-t.b-t.c,o2=n2-t.a-t.b-t.d,o3=n3-t.a-t.c-t.d,o0=W-t.a-t.b-t.c-t.d-o1-o2-o3; t.tot=F[W]/(F[t.a]*F[t.b]*F[t.c]*F[t.d]*F[o1]*F[o2]*F[o3]*F[o0]); t.d23=t.m[1]==t.m[2]&&t.b==0&&t.c==0&&o2==0&&o3==0; t.d12=t.m[0]==t.m[1]&&t.c==0&&t.d==0&&o1==0&&o2==0; T.push_back(t);} fclose(f);
  // kinds with specials i(bit0) q(bit1) r(bit2), zones 0..3
  map<char,Kind> K3={{'G',{8,7,0}},{'A',{1,1,0}},{'B',{14,1,6}},{'L',{3,2,0}},{'M',{7,4,0}}}, K1={{'A',{1,1,0}},{'B',{2,1,0}}};
  const char*mon[15]={"GG","AA","BB","LL","MM","AA","AB","AL","AM","BB","BL","BM","LL","LM","MM"}; int deg[15]={0,1,1,1,1,2,2,2,2,2,2,2,2,2,2};
  FILE*g=fopen((o+".phi").c_str(),"wb"); vector<double> row(N); 
  for(int i=0;i<v;i++)for(int q=i+1;q<v;q++)for(int r=q+1;r<=v-n+2;r++){ int sp[3]={i,q,r}; for(int e=0;e<15;e++){ fill(row.begin(),row.end(),0.); Kind K[3]={K3['G'],K3[mon[e][0]],K3[mon[e][1]]};
      for(auto&t:T){ if(deg[e]<2&&!t.d23)continue; if(deg[e]==0&&!t.d12)continue; double w=ways(K,t,sp,3); if(w)row[t.id]+=w/t.tot; } fwrite(row.data(),8,N,g);} }
  fclose(g); g=fopen((o+".psi").c_str(),"wb"); const char*m1[10]={"","AAA","BBB","ABB","AAA","BBB","AAB","ABB","AAA","BBB"}; int nd[10]={0,1,1,2,2,2,3,3,3,3};
  for(int i=0;i<v;i++)for(int e=0;e<10;e++){ fill(row.begin(),row.end(),0.); if(e){ Kind K[3]={K1[m1[e][0]],K1[m1[e][1]],K1[m1[e][2]]}; for(auto&t:T){ if(nd[e]<3&&!t.d23)continue; if(nd[e]<2&&!t.d12)continue; double w=ways(K,t,&i,1); if(w)row[t.id]+=w/t.tot; } } fwrite(row.data(),8,N,g);} fclose(g); }
