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
#define NPT 48
#define MAXT 32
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
int MI[15],MJ[15]; 
#define NU 28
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
    u64 pm1[6]={km, mul(km,n), mul(km,km), mul(km,mul(n,n)), mul(km,mul(n,km)), mul(km,mul(km,km))};
    u64 pm0[6]={k,mul(k,n),mul(k,k),mul(k,mul(n,n)),mul(k,mul(n,k)),mul(k,mul(k,k))};
    for(int j=0;j<6;j++) row[c++]=mul(pm1[j],r1);
    for(int j=0;j<6;j++) row[c++]=sub(0,pm0[j]);
    for(int m=0;m<15;m++){u64 a=mul(pw(n,MI[m]),pw(k,MJ[m])), b=mul(pw(n1,MI[m]),pw(k,MJ[m])); row[c++]=sub(mul(a,i0),mul(mul(b,i1),r2));}
    row[c]=P0; nr++;}
  if(nr<NU+2) return 0;
  if(!solve(nr,sol)) return 0;
  if(sol[0]==0) return 0;
  for(int m=0;m<6;m++) if(sol[1+m]!=mul(sol[7+m],sol[0])) return 0;
  return 1;}
int main(int argc,char**argv){
  // args: family(54|32) zn zd alpha beta [kmaxnz]
  int fam=atoi(argv[1]); u64 z=fr(atol(argv[2]),atol(argv[3])); u64 al=fr(atol(argv[4]),1), be=fr(atol(argv[5]),1);
  int kmaxnz=argc>6?atoi(argv[6]):3; int part=argc>7?atoi(argv[7]):0, nparts=argc>8?atoi(argv[8]):1;
  {int m=0; for(int i=0;i<=4;i++) for(int j=0;j<=4-i;j++){MI[m]=i;MJ[m]=j;m++;}}
  srand(12345); for(int p=0;p<NPT;p++){PN[p]=((u64)rand()*1000003ULL+rand())%PR; PK[p]=((u64)rand()*999983ULL+rand())%PR;}
  u64 nb[4]; int ntot[4], nnb;
  if(fam==54){nb[0]=fr(1,2);nb[1]=fr(1,3);nb[2]=fr(2,3);nb[3]=1; ntot[0]=ntot[1]=ntot[2]=1; ntot[3]=-3; nnb=4;}
  else {nb[0]=fr(1,2);nb[1]=1;ntot[0]=3;ntot[1]=-3;nnb=2;}
  int tid[4][3]; for(int i=0;i<nnb;i++) for(int t=-1;t<=1;t++) tid[i][t+1]=addtype(nb[i],1,t);
  long KBn[8]={1,1,2,1,1,3,1,5},KBd[8]={2,3,3,1,4,4,6,6}; int kid[8]; for(int i=0;i<8;i++) kid[i]=addtype(fr(KBn[i],KBd[i]),0,1);
  int t2[2][3]; for(int i=0;i<2;i++) for(int t=-1;t<=1;t++) t2[i][t+1]=addtype(i==0?fr(1,2):1,2,t);
  precompute();
  // k combos
  static int kc_n[700],kc_i[700][3],kc_e[700][3]; int nkc=0; kc_n[nkc++]=0;
  for(int r=1;r<=kmaxnz;r++){int idx[3]; 
    for(idx[0]=0;idx[0]<8;idx[0]++) for(idx[1]=(r>1?idx[0]+1:8);idx[1]<(r>1?8:9);idx[1]++) for(idx[2]=(r>2?idx[1]+1:8);idx[2]<(r>2?8:9);idx[2]++){
      for(int es=0;es<(1<<r);es++){kc_n[nkc]=r; for(int q=0;q<r;q++){kc_i[nkc][q]=kid[idx[q]]; kc_e[nkc][q]=(es>>q&1)?1:-1;} nkc++;}}}
  fprintf(stderr,"kcombos %d\n",nkc);
  // enumerate (ep,em) per base in [-1,2]
  int opts=16; long total=0,found=0; int combo[4]; int ncomb=1; for(int i=0;i<nnb;i++) ncomb*=opts;
  for(int cc=0;cc<ncomb;cc++){ if(cc%nparts!=part) continue;
    int x=cc, ty[16],ex[16],nf=0, ok=1, hasterm=0;
    for(int i=0;i<nnb;i++){int o=x%opts; x/=opts; int ep=o%4-1, em=o/4-1, en=ntot[i]-ep-em; if(en<-3||en>3){ok=0;break;}
      if(en){ty[nf]=tid[i][1];ex[nf++]=en;} if(ep){ty[nf]=tid[i][2];ex[nf++]=ep;} if(em){ty[nf]=tid[i][0];ex[nf++]=em; if(nb[i]==1&&em<0) hasterm=1;}}
    if(!ok||!hasterm) continue;
    int pairs[13][4]; int np=0; pairs[np][0]=-1; np++;
    if(fam==32){int tt[6][2]={{1,-1},{-1,1},{1,0},{0,1},{-1,0},{0,-1}}; for(int bi=0;bi<2;bi++) for(int q=0;q<6;q++){pairs[np][0]=t2[bi][tt[q][0]+1];pairs[np][1]=t2[bi][tt[q][1]+1];pairs[np][2]=bi;pairs[np][3]=q; np++;}}
    for(int pa=0;pa<np;pa++) for(int pe=-1;pe<=1;pe+=2) { if(pa==0&&pe==1) continue;
    int nf0=nf; int tyb[20],exb[20]; memcpy(tyb,ty,sizeof(int)*nf); memcpy(exb,ex,sizeof(int)*nf);
    if(pa>0){tyb[nf0]=pairs[pa][0];exb[nf0++]=pe; tyb[nf0]=pairs[pa][1];exb[nf0++]=-pe;}
    for(int kc=0;kc<nkc;kc++){int nf2=nf0; int ty2[24],ex2[24]; memcpy(ty2,tyb,sizeof(int)*nf0); memcpy(ex2,exb,sizeof(int)*nf0);
      for(int q=0;q<kc_n[kc];q++){ty2[nf2]=kc_i[kc][q];ex2[nf2++]=kc_e[kc][q];}
      // D candidates
      long Dss[24],Dts[24]; u64 Dcs[24]; int nd=0; Dss[nd]=0;Dts[nd]=0;Dcs[nd++]=1;
      for(int f=0;f<nf0;f++){FT*T=&ftypes[tyb[f]]; Dss[nd]=T->s; Dts[nd]=T->t; Dcs[nd++]= exb[f]>0? sub(T->b,1): T->b;}
      for(int d=0;d<nd;d++){u64 sol[NU]; total++;
        if(test(nf2,ty2,ex2,z,al,be,Dss[d],Dts[d],Dcs[d],33,sol) && test(nf2,ty2,ex2,z,al,be,Dss[d],Dts[d],Dcs[d],NPT,sol)){
          found++; printf("FOUND kernel:"); for(int f=0;f<nf2;f++){FT*T=&ftypes[ty2[f]]; printf(" [b=%llu s=%d t=%d e=%d]",(unsigned long long)T->b,T->s,T->t,ex2[f]);}
          printf(" D=(%ld,%ld,%llu) u=%llu\n",Dss[d],Dts[d],(unsigned long long)Dcs[d],(unsigned long long)sol[0]); fflush(stdout);}}}}}
  fprintf(stderr,"tests %ld found %ld\n",total,found); return 0;}
