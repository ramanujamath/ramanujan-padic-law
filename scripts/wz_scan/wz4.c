// wz4.c (2026-12-28): as wz_cutoff.c, but Pochhammer shifts t in [-T,T] (default 2) for all six factors.
// Variant of wz.c without the termination condition (no factor 1/(n-k)! required), for pairs used with a mod-p cut-off; kernels with no k-dependence are skipped.
// Fast WZ-pair scan: F=P(n,k)H, G=Q(n,k)/D(n,k) H, F(n,k-1)-F(n,k)=G(n+1,k)-G(n,k), F(n,0)=(alpha+beta n)H(n,0).
// H = z^n x^k prod (b)_{s n + t k}^e ; x free (linearized). Arithmetic mod 2^61-1.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static const u64 PR=(1ULL<<61)-1;
static inline u64 md(u128 x){u64 lo=(u64)(x&PR), hi=(u64)(x>>61); u64 r=lo+hi; if(r>=PR) r-=PR; return r;}
static inline u64 mul(u64 a,u64 b){return md((u128)a*b);}
static inline u64 add(u64 a,u64 b){u64 r=a+b; if(r>=PR) r-=PR; return r;}
static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+PR-b;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
static u64 inv(u64 a){return pw(a,PR-2);}
static u64 fr(long a,long b){u64 x=(u64)((a%(long)PR+(long)PR)%(long)PR), y=(u64)((b%(long)PR+(long)PR)%(long)PR);return mul(x,inv(y));}
#define NPT 36
#define MAXT 48
typedef struct {u64 b; int s,t;} FT;
FT ftypes[MAXT]; int nft=0;
u64 PN[NPT],PK[NPT];
u64 A[NPT][MAXT],C[NPT][MAXT],IA[NPT][MAXT],IC[NPT][MAXT]; int bad[NPT][MAXT];
static u64 sr(u64 b,u64 L,int d,int *z){u64 r=1; if(d>0){for(int i=0;i<d;i++) r=mul(r,add(add(b,L),(u64)i));}
  else if(d<0){u64 q=1; for(int i=1;i<=-d;i++) q=mul(q,sub(add(b,L),(u64)i)); if(!q){*z=1;return 0;} r=inv(q);} if(!r)*z=1; return r;}
int addtype(u64 b,int s,int t){for(int i=0;i<nft;i++) if(ftypes[i].b==b&&ftypes[i].s==s&&ftypes[i].t==t) return i; ftypes[nft].b=b;ftypes[nft].s=s;ftypes[nft].t=t; return nft++;}
void precompute(){for(int p=0;p<NPT;p++) for(int i=0;i<nft;i++){int z=0; u64 L=add(mul((u64)(ftypes[i].s+PR)%PR,PN[p]), mul((u64)((ftypes[i].t+(long)PR)%PR),PK[p]));
  u64 a=sr(ftypes[i].b,L,-ftypes[i].t,&z), c=sr(ftypes[i].b,L,ftypes[i].s,&z); bad[p][i]=z; A[p][i]=a;C[p][i]=c; IA[p][i]=a?inv(a):0; IC[p][i]=c?inv(c):0;}}
// monomials for Q: n^i k^j, i+j<=3
int MI[10],MJ[10]; 
#define NU 17
static u64 M[NPT][NU+1];
int solve(int nr,u64 *sol){int piv[NU],r=0; for(int c=0;c<NU;c++){int pr=-1; for(int i=r;i<nr;i++) if(M[i][c]){pr=i;break;} if(pr<0){piv[c]=-1;continue;}
  if(pr!=r) for(int j=0;j<=NU;j++){u64 t=M[r][j];M[r][j]=M[pr][j];M[pr][j]=t;}
  u64 iv=inv(M[r][c]); for(int j=0;j<=NU;j++) M[r][j]=mul(M[r][j],iv);
  for(int i=0;i<nr;i++) if(i!=r&&M[i][c]){u64 f=M[i][c]; for(int j=0;j<=NU;j++) M[i][j]=sub(M[i][j],mul(f,M[r][j]));}
  piv[c]=r; r++;}
  for(int i=r;i<nr;i++) if(M[i][NU]) return 0;
  for(int c=0;c<NU;c++) sol[c]=piv[c]>=0?M[piv[c]][NU]:0; return 1;}
// kernel: list of (type index, exponent)
int test(int nf,int *ty,int *ex,u64 z,u64 al,u64 be,long Ds,long Dt,u64 Dc,int npts,u64 *sol){
  int nr=0;
  for(int p=0;p<npts;p++){u64 n=PN[p],k=PK[p]; u64 r1=1,r2=z; int skip=0;
    for(int f=0;f<nf;f++){int i=ty[f],e=ex[f]; if(bad[p][i]){skip=1;break;}
      if(e>0){r1=mul(r1,pw(A[p][i],e)); r2=mul(r2,pw(C[p][i],e));} else {r1=mul(r1,pw(IA[p][i],-e)); r2=mul(r2,pw(IC[p][i],-e));}}
    if(skip) continue;
    u64 d0=add(add(mul((Ds%(long)PR+PR)%PR,n),mul((Dt%(long)PR+PR)%PR,k)),Dc); u64 d1=add(d0,(Ds%(long)PR+PR)%PR);
    if(!d0||!d1) continue; u64 i0=inv(d0),i1=inv(d1); u64 km=sub(k,1),n1=add(n,1);
    u64 P0=add(al,mul(be,n)); u64 *row=M[nr]; int c=0;
    row[c++]=mul(P0,r1);
    u64 pm1[3]={km, mul(km,n), mul(km,km)}; u64 pm0[3]={k,mul(k,n),mul(k,k)};
    for(int j=0;j<3;j++) row[c++]=mul(pm1[j],r1);
    for(int j=0;j<3;j++) row[c++]=sub(0,pm0[j]);
    for(int m=0;m<10;m++){u64 a=mul(pw(n,MI[m]),pw(k,MJ[m])), b=mul(pw(n1,MI[m]),pw(k,MJ[m])); row[c++]=sub(mul(a,i0),mul(mul(b,i1),r2));}
    row[c]=P0; nr++;}
  if(nr<NU+2) return 0;
  if(!solve(nr,sol)) return 0;
  if(sol[0]==0) return 0;
  for(int m=0;m<3;m++) if(sol[1+m]!=mul(sol[4+m],sol[0])) return 0;
  return 1;}
int main(int argc,char**argv){
  // args: family(54|32) zn zd alpha beta [kmaxnz]
  int fam=atoi(argv[1]); u64 z=fr(atol(argv[2]),atol(argv[3])); u64 al=fr(atol(argv[4]),1), be=fr(atol(argv[5]),1);
  int kmaxnz=argc>6?atoi(argv[6]):3; int part=argc>7?atoi(argv[7]):0, nparts=argc>8?atoi(argv[8]):1;
  {int m=0; for(int i=0;i<=3;i++) for(int j=0;j<=3-i;j++){MI[m]=i;MJ[m]=j;m++;}}
  srand(12345); for(int p=0;p<NPT;p++){PN[p]=((u64)rand()*1000003ULL+rand())%PR; PK[p]=((u64)rand()*999983ULL+rand())%PR;}
  // wz4: kernel = z^n x^k (1/2)_{n+t1 k}(1/3)_{n+t2 k}(2/3)_{n+t3 k} / [(1)_{n+u1 k}(1)_{n+u2 k}(1)_{n+u3 k}] * k-only factors,
  // t_i in [-T,T], u1<=u2<=u3 in [-T,T]; Guillera's pairs for the s=1/3 series need t=2 (e.g. (1)_{n+2k}).
  int T=argc>9?atoi(argv[9]):2; (void)fam;
  u64 nbv[3]={fr(1,2),fr(1,3),fr(2,3)}; int tn[3][5]; int td[5];
  for(int i=0;i<3;i++) for(int t=-T;t<=T;t++) tn[i][t+T]=addtype(nbv[i],1,t);
  for(int t=-T;t<=T;t++) td[t+T]=addtype(1,1,t);
  long KBn[8]={1,1,2,1,1,3,1,5},KBd[8]={2,3,3,1,4,4,6,6}; int kid[8]; for(int i=0;i<8;i++) kid[i]=addtype(fr(KBn[i],KBd[i]),0,1);
  precompute();
  static int kc_n[700],kc_i[700][3],kc_e[700][3]; int nkc=0; kc_n[nkc++]=0;
  for(int r=1;r<=kmaxnz;r++){int idx[3];
    for(idx[0]=0;idx[0]<8;idx[0]++) for(idx[1]=(r>1?idx[0]+1:8);idx[1]<(r>1?8:9);idx[1]++) for(idx[2]=(r>2?idx[1]+1:8);idx[2]<(r>2?8:9);idx[2]++){
      for(int es=0;es<(1<<r);es++){kc_n[nkc]=r; for(int q=0;q<r;q++){kc_i[nkc][q]=kid[idx[q]]; kc_e[nkc][q]=(es>>q&1)?1:-1;} nkc++;}}}
  int W=2*T+1; long total=0,found=0; long cc=0;
  for(int a=0;a<W;a++) for(int b=0;b<W;b++) for(int c=0;c<W;c++) for(int u1=0;u1<W;u1++) for(int u2=u1;u2<W;u2++) for(int u3=u2;u3<W;u3++){
    if((cc++)%nparts!=part) continue;
    int ty[12],ex[12],nf=0;
    ty[nf]=tn[0][a];ex[nf++]=1; ty[nf]=tn[1][b];ex[nf++]=1; ty[nf]=tn[2][c];ex[nf++]=1;
    if(u1==u2&&u2==u3){ty[nf]=td[u1];ex[nf++]=-3;}
    else if(u1==u2){ty[nf]=td[u1];ex[nf++]=-2; ty[nf]=td[u3];ex[nf++]=-1;}
    else if(u2==u3){ty[nf]=td[u1];ex[nf++]=-1; ty[nf]=td[u2];ex[nf++]=-2;}
    else {ty[nf]=td[u1];ex[nf++]=-1; ty[nf]=td[u2];ex[nf++]=-1; ty[nf]=td[u3];ex[nf++]=-1;}
    for(int kc=0;kc<nkc;kc++){int nf2=nf; int ty2[20],ex2[20]; memcpy(ty2,ty,sizeof(int)*nf); memcpy(ex2,ex,sizeof(int)*nf);
      for(int q=0;q<kc_n[kc];q++){ty2[nf2]=kc_i[kc][q];ex2[nf2++]=kc_e[kc][q];}
      {int hk=kc_n[kc]>0; for(int f=0;f<nf;f++) if(ftypes[ty[f]].t!=0) hk=1; if(!hk) continue;}
      long Dss[24],Dts[24]; u64 Dcs[24]; int nd=0; Dss[nd]=0;Dts[nd]=0;Dcs[nd++]=1;
      for(int f=0;f<nf;f++){FT*Tt=&ftypes[ty[f]]; Dss[nd]=Tt->s; Dts[nd]=Tt->t; Dcs[nd++]= ex[f]>0? sub(Tt->b,1): Tt->b;}
      for(int d=0;d<nd;d++){u64 sol[NU]; total++;
        if(test(nf2,ty2,ex2,z,al,be,Dss[d],Dts[d],Dcs[d],22,sol) && test(nf2,ty2,ex2,z,al,be,Dss[d],Dts[d],Dcs[d],NPT,sol)){
          found++; printf("FOUND kernel:"); for(int f=0;f<nf2;f++){FT*Tt=&ftypes[ty2[f]]; printf(" [b=%llu s=%d t=%d e=%d]",(unsigned long long)Tt->b,Tt->s,Tt->t,ex2[f]);}
          printf(" D=(%ld,%ld,%llu) u=%llu\n",Dss[d],Dts[d],(unsigned long long)Dcs[d],(unsigned long long)sol[0]); fflush(stdout);}}}}
  fprintf(stderr,"tests %ld found %ld\n",total,found); return 0;}
