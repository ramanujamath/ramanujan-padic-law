// wzg2.c (2026-12-28): WZ scan in Guillera's ansatz with general kernels.
//   G(n,k) = z'^n y^k B(n,k) R(n,k),  R = [(a+bn) Pr(n,0) + k U(n,k)] / Pr(n,k)
//   F(n,k) = z'^n y^k B(n,k) S(n,k),  S = n V(n,k) / Qs(n,k)
//   G(n,k+1) - G(n,k) = F(n+1,k) - F(n,k)
// B(n,k) = phi(k) prod_i [ (c_i)_{s_i n + t_i k} / (c_i)_{t_i k} ]^{e_i},  B(n,0) z'^n = z^n (1/2)_n(1/3)_n(2/3)_n/(1)_n^3.
// Pr: factors of den(B(n+1,k)/B(n,k)) not vanishing at (-1,0); Qs: factors of den(B(n,k+1)/B(n,k)) not vanishing at (0,-1).
// Validated on Guillera's pair for z=1/2 (6n+1): config 0, slots t=(1,0,0 | 1,2,0), phi=(1/3)_k(2/3)_k/(1)_k^2.
// Usage: ./wzg2 zn zd a b [part nparts] [maxdeg] [T] [confmask] [phimask] [qmode] [smax]
// qmode=1: Qs keeps only the factors that involve n.
// T: shift range [-T,T] for every slot (3 needed for Guillera's z=-9/16 pair); masks select configs / phi options (bit i).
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
static u64 fl(long a){return (u64)((a%(long)PR+(long)PR)%(long)PR);}
static u64 fr(long a,long b){return mul(fl(a),inv(fl(b)));}
typedef struct {long an,ad; int bn,gk;} LF;
static inline u64 lfv(const LF*f,u64 n,u64 k){return add(add(fr(f->an,f->ad),mul(fl(f->bn),n)),mul(fl(f->gk),k));}
static int lfzero(const LF*f,long n,long k){return f->an + f->ad*((long)f->bn*n + (long)f->gk*k) == 0;}
#define MAXU 72
#define NPTS 90
static u64 M[NPTS][MAXU+1];
static int solve(int nr,int nu,u64*sol){int piv[MAXU],r=0;
  for(int c=0;c<nu;c++){int pr=-1; for(int i=r;i<nr;i++) if(M[i][c]){pr=i;break;} if(pr<0){piv[c]=-1;continue;}
    if(pr!=r) for(int j=c;j<=nu;j++){u64 t=M[r][j];M[r][j]=M[pr][j];M[pr][j]=t;}
    u64 iv=inv(M[r][c]); for(int j=c;j<=nu;j++) M[r][j]=mul(M[r][j],iv);
    for(int i=0;i<nr;i++) if(i!=r&&M[i][c]){u64 f=M[i][c]; for(int j=c;j<=nu;j++) M[i][j]=sub(M[i][j],mul(f,M[r][j]));}
    piv[c]=r; r++;}
  for(int i=r;i<nr;i++) if(M[i][nu]) return 0;
  for(int c=0;c<nu;c++){ if(piv[c]<0) return -1; sol[c]=M[piv[c]][nu]; }
  return 1;}
typedef struct {long cn,cd; int s,e,tmin,tmax;} SLOT;
typedef struct {int ns; SLOT sl[8]; long zmn,zmd; const char*name;} CONF;
static CONF confs[]={
  {6,{{1,2,1,1,-2,2},{1,3,1,1,-2,2},{2,3,1,1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2}},1,1,"C1"},
  {8,{{1,2,1,1,-2,2},{1,3,1,1,-2,2},{2,3,1,1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,2,1,1,-2,2},{1,2,1,-1,-2,2}},1,1,"C2"},
  {8,{{1,2,1,1,-2,2},{1,3,1,1,-2,2},{2,3,1,1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,1,-2,2},{1,1,1,-1,-2,2}},1,1,"C3"},
  {7,{{1,2,1,1,-2,2},{1,2,1,1,-2,2},{1,3,1,1,-2,2},{2,3,1,1,-2,2},{1,1,2,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2}},4,1,"C4"},
  {6,{{1,1,3,1,-3,3},{1,2,1,1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2}},1,27,"C7"},
  {7,{{1,3,1,1,-2,2},{2,3,1,1,-2,2},{1,1,2,1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2},{1,1,1,-1,-2,2}},1,4,"C9"},
};
#define NCONF (int)(sizeof(confs)/sizeof(confs[0]))
// phi(k+1)/phi(k) = prod (c+k)^e ; options
typedef struct {int nf; long cn[4],cd[4]; int e[4]; const char*name;} PHI;
static PHI phis[]={
  {0,{0},{1},{0},"1"},
  {3,{1,2,1},{3,3,1},{1,1,-2},"(1/3)(2/3)/(1)^2"},{3,{1,2,1},{3,3,1},{-1,-1,2},"(1)^2/((1/3)(2/3))"},
  {3,{1,5,1},{6,6,1},{1,1,-2},"(1/6)(5/6)/(1)^2"},{3,{1,5,1},{6,6,1},{-1,-1,2},"(1)^2/((1/6)(5/6))"},
  {2,{1,1},{2,1},{2,-2},"(1/2)^2/(1)^2"},{2,{1,1},{2,1},{-2,2},"(1)^2/(1/2)^2"},
  {3,{1,3,1},{4,4,1},{1,1,-2},"(1/4)(3/4)/(1)^2"},{3,{1,3,1},{4,4,1},{-1,-1,2},"(1)^2/((1/4)(3/4))"},
  {2,{1,1},{2,1},{1,-1},"(1/2)/(1)"},{2,{1,1},{2,1},{-1,1},"(1)/(1/2)"},
};
#define NPHI (int)(sizeof(phis)/sizeof(phis[0]))
static u64 PN[NPTS],PK[NPTS];
static long total=0,found=0; static long phimask=-1; static int qmode=0, smax=6; static u64 Z; static long A,Bc; static int maxdeg;
static void test_kernel(CONF*cf,int*ts,int ph,const char*cname){
  LF rnN[32],rnD[32],rkN[48],rkD[48]; int nrnN=0,nrnD=0,nrkN=0,nrkD=0;
  for(int i=0;i<cf->ns;i++){SLOT*S=&cf->sl[i]; int t=ts[i];
    for(int j=0;j<S->s;j++){LF L={S->cn+(long)j*S->cd,S->cd,S->s,t}; if(S->e>0) rnN[nrnN++]=L; else rnD[nrnD++]=L;}
    if(!t) continue;
    LF *Nn=(S->e>0)?rkN:rkD, *Dd=(S->e>0)?rkD:rkN; int *nN=(S->e>0)?&nrkN:&nrkD, *nD=(S->e>0)?&nrkD:&nrkN;
    if(t>0){for(int j=0;j<t;j++){LF x={S->cn+(long)j*S->cd,S->cd,S->s,t}; Nn[(*nN)++]=x; LF y={S->cn+(long)j*S->cd,S->cd,0,t}; Dd[(*nD)++]=y;}}
    else {int m=-t; for(int j=1;j<=m;j++){LF x={S->cn-(long)j*S->cd,S->cd,0,t}; Nn[(*nN)++]=x; LF y={S->cn-(long)j*S->cd,S->cd,S->s,t}; Dd[(*nD)++]=y;}}
  }
  PHI*P=&phis[ph];
  for(int i=0;i<P->nf;i++){int e=P->e[i]; LF L={P->cn[i],P->cd[i],0,1}; for(int q=0;q<(e>0?e:-e);q++){ if(e>0) rkN[nrkN++]=L; else rkD[nrkD++]=L; }}
  // cancel identical factors between numerator and denominator lists
  for(int i=0;i<nrkN;i++) for(int j=0;j<nrkD;j++) if(rkN[i].bn==rkD[j].bn&&rkN[i].gk==rkD[j].gk&&rkN[i].an*rkD[j].ad==rkD[j].an*rkN[i].ad){rkN[i]=rkN[--nrkN]; rkD[j]=rkD[--nrkD]; i--; break;}
  for(int i=0;i<nrnN;i++) for(int j=0;j<nrnD;j++) if(rnN[i].bn==rnD[j].bn&&rnN[i].gk==rnD[j].gk&&rnN[i].an*rnD[j].ad==rnD[j].an*rnN[i].ad){rnN[i]=rnN[--nrnN]; rnD[j]=rnD[--nrnD]; i--; break;}
  LF Pr[32],Qs[48]; int r=0,s=0;
  for(int i=0;i<nrnD;i++) if(!lfzero(&rnD[i],-1,0)) Pr[r++]=rnD[i];
  for(int i=0;i<nrkD;i++) if(!lfzero(&rkD[i],0,-1) && (qmode==0 || rkD[i].bn!=0)) Qs[s++]=rkD[i];
  if(r>3||s>smax) return;
  u64 z=mul(Z,fr(cf->zmn,cf->zmd));
  int dl=getenv("WZD0")?0:1; for(int dU=0;dU<=dl;dU++) for(int dV=0;dV<=dl;dV++){
    int degU=r+dU, degV=s+dV; if(degU>maxdeg+1||degV>maxdeg+3) continue;
    int nUm=(degU+1)*(degU+2)/2, nVm=(degV+1)*(degV+2)/2; int nu=1+2*nUm+nVm; if(nu>MAXU) continue;
    int npts=nu+10; if(npts>NPTS) npts=NPTS;
    int UI[64],UJ[64],VI[64],VJ[64]; {int m=0; for(int i=0;i<=degU;i++) for(int j=0;j<=degU-i;j++){UI[m]=i;UJ[m]=j;m++;}}
    {int m=0; for(int i=0;i<=degV;i++) for(int j=0;j<=degV-i;j++){VI[m]=i;VJ[m]=j;m++;}}
    int nr=0;
    for(int p=0;p<npts;p++){u64 n=PN[p],k=PK[p],k1=add(k,1),n1=add(n,1);
      u64 rn=1,rk=1,prk=1,prk1=1,pr0=1,qs=1,qs1=1,d;
      for(int i=0;i<nrnN;i++) rn=mul(rn,lfv(&rnN[i],n,k));
      d=1; for(int i=0;i<nrnD;i++) d=mul(d,lfv(&rnD[i],n,k)); if(!d) continue; rn=mul(rn,inv(d));
      for(int i=0;i<nrkN;i++) rk=mul(rk,lfv(&rkN[i],n,k));
      d=1; for(int i=0;i<nrkD;i++) d=mul(d,lfv(&rkD[i],n,k)); if(!d) continue; rk=mul(rk,inv(d));
      for(int i=0;i<r;i++){prk=mul(prk,lfv(&Pr[i],n,k)); prk1=mul(prk1,lfv(&Pr[i],n,k1)); pr0=mul(pr0,lfv(&Pr[i],n,0));}
      for(int i=0;i<s;i++){qs=mul(qs,lfv(&Qs[i],n,k)); qs1=mul(qs1,lfv(&Qs[i],n1,k));}
      if(!prk||!prk1||!qs||!qs1) continue;
      u64 iprk=inv(prk),iprk1=inv(prk1),iqs=inv(qs),iqs1=inv(qs1);
      u64 ab=add(fl(A),mul(fl(Bc),n)); u64 *row=M[nr]; int c=0;
      u64 pn[16],pk[16],pk1[16],pn1[16]; pn[0]=pk[0]=pk1[0]=pn1[0]=1; for(int i=1;i<16;i++){pn[i]=mul(pn[i-1],n);pk[i]=mul(pk[i-1],k);pk1[i]=mul(pk1[i-1],k1);pn1[i]=mul(pn1[i-1],n1);}
      row[c++]=mul(mul(rk,mul(ab,pr0)),iprk1);
      u64 a1=mul(mul(rk,k1),iprk1), a0=mul(k,iprk);
      for(int m=0;m<nUm;m++) row[c++]=mul(a1,mul(pn[UI[m]],pk1[UJ[m]]));
      for(int m=0;m<nUm;m++) row[c++]=sub(0,mul(a0,mul(pn[UI[m]],pk[UJ[m]])));
      u64 b1=mul(mul(z,mul(rn,n1)),iqs1), b0=mul(n,iqs);
      for(int m=0;m<nVm;m++) row[c++]=sub(mul(b0,mul(pn[VI[m]],pk[VJ[m]])),mul(b1,mul(pn1[VI[m]],pk[VJ[m]])));
      row[c]=mul(mul(ab,pr0),iprk);
      nr++;}
    total++;
    if(nr<nu+4) continue;
    u64 sol[MAXU]; if(solve(nr,nu,sol)!=1) continue;
    u64 y=sol[0]; if(!y) continue; int ok=1;
    for(int m=0;m<nUm;m++) if(sol[1+m]!=mul(y,sol[1+nUm+m])){ok=0;break;}
    if(!ok) continue;
    found++; printf("FOUND %s phi=%s t=(",cname,phis[ph].name); for(int i=0;i<cf->ns;i++) printf("%s%d",i?",":"",ts[i]);
    printf(") r=%d s=%d degU=%d degV=%d y=%llu\n",r,s,degU,degV,(unsigned long long)y); fflush(stdout);
  }
}
int main(int argc,char**argv){
  Z=fr(atol(argv[1]),atol(argv[2])); A=atol(argv[3]); Bc=atol(argv[4]);
  int part=argc>5?atoi(argv[5]):0, nparts=argc>6?atoi(argv[6]):1; maxdeg=argc>7?atoi(argv[7]):3;
  int T=argc>8?atoi(argv[8]):0; qmode=argc>11?atoi(argv[11]):0; smax=argc>12?atoi(argv[12]):6; long cmask=argc>9?atol(argv[9]):-1; phimask=argc>10?atol(argv[10]):-1;
  if(T>0) for(int ci=0;ci<NCONF;ci++) for(int i=0;i<confs[ci].ns;i++){ int tt=confs[ci].sl[i].s==3?T+1:T; confs[ci].sl[i].tmin=-tt; confs[ci].sl[i].tmax=tt; }
  srand(4242); for(int p=0;p<NPTS;p++){PN[p]=((u64)rand()*1000003ULL+rand())%PR; PK[p]=((u64)rand()*999983ULL+rand())%PR;}
  long cnt=0;
  if(getenv("WZT")){ int ci=atoi(getenv("WZC")); int ts[8]; char*q=getenv("WZT"); for(int i=0;i<confs[ci].ns;i++){ts[i]=(int)strtol(q,&q,10); if(*q==',') q++;}
    for(int ph=0;ph<NPHI;ph++) test_kernel(&confs[ci],ts,ph,confs[ci].name); fprintf(stderr,"single kernel: tests %ld found %ld\n",total,found); return 0; }
  for(int ci=0;ci<NCONF;ci++){ if(!(cmask>>ci&1)) continue; CONF*cf=&confs[ci]; int ts[8]; int ns=cf->ns;
    for(int i=0;i<ns;i++) ts[i]=cf->sl[i].tmin;
    while(1){
      // canonical: nondecreasing t within runs of identical slots
      int canon=1; for(int i=1;i<ns;i++){SLOT*a=&cf->sl[i-1],*b=&cf->sl[i]; if(a->cn==b->cn&&a->cd==b->cd&&a->s==b->s&&a->e==b->e&&ts[i]<ts[i-1]) {canon=0;break;}}
      int allz=1; for(int i=0;i<ns;i++) if(ts[i]) allz=0;
      // balanced pairs (C2,C3): the two extra slots must differ
      if(canon && (ci==1||ci==2) && ts[6]==ts[7]) canon=0;
      if(canon && !allz){ if((cnt++)%nparts==part) for(int ph=0;ph<NPHI;ph++) if(phimask>>ph&1) test_kernel(cf,ts,ph,cf->name); }
      int i=0; while(i<ns && ts[i]==cf->sl[i].tmax){ts[i]=cf->sl[i].tmin;i++;} if(i==ns) break; ts[i]++;
    }
  }
  fprintf(stderr,"kernels %ld tests %ld found %ld\n",cnt,total,found); return 0;}
