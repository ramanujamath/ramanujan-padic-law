// wzg.c (2026-12-28): WZ-pair scan in Guillera's ansatz (Ramanujan J. 22 (2010), Sect. 3).
//   G(n,k) = z^n y^k B(n,k) R(n,k),  R = [(a+bn) Pr(n,0) + k U(n,k)] / Pr(n,k),
//   F(n,k) = z^n y^k B(n,k) S(n,k),  S = n V(n,k) / Qs(n,k),
//   G(n,k+1) - G(n,k) = F(n+1,k) - F(n,k),
// with B(n,k) = prod_i (c_i + t_i k)_n^{e_i}, B(n,0) = (1/2)_n (1/3)_n (2/3)_n / (1)_n^3 (or (1/2)_n^3/(1)_n^3).
// Pr = factors of den(B(n+1,k)/B(n,k)) not vanishing at (n,k)=(-1,0); Qs = factors of den(B(n,k+1)/B(n,k)) not vanishing at (0,-1).
// deg U = deg Pr + dU, deg V = deg Qs + dV. Unknowns y, y*d, d, e (linearized; consistency y*d = y.d checked).
// Arithmetic modulo 2^61-1 at random points. Usage: ./wzg FAM zn zd a b [T] [dmax]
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
// linear factor alpha + beta*n + gamma*k with rational coefficients (kept as u64 mod PR, plus exact rationals for vanishing tests)
typedef struct {long an,ad; int bn,gk;} LF; // value = an/ad + bn*n + gk*k
static u64 lfv(const LF*f,u64 n,u64 k){return add(add(fr(f->an,f->ad),mul(fl(f->bn),n)),mul(fl(f->gk),k));}
static int lfzero(const LF*f,long n,long k){ // exact test an/ad + bn*n + gk*k == 0
  return f->an + (long)f->ad*(f->bn*n + f->gk*k) == 0;}
#define MAXU 64
#define NPTS 80
static u64 M[NPTS][MAXU+1];
static int solve(int nr,int nu,u64*sol){int piv[MAXU],r=0;
  for(int c=0;c<nu;c++){int pr=-1; for(int i=r;i<nr;i++) if(M[i][c]){pr=i;break;} if(pr<0){piv[c]=-1;continue;}
    if(pr!=r) for(int j=0;j<=nu;j++){u64 t=M[r][j];M[r][j]=M[pr][j];M[pr][j]=t;}
    u64 iv=inv(M[r][c]); for(int j=0;j<=nu;j++) M[r][j]=mul(M[r][j],iv);
    for(int i=0;i<nr;i++) if(i!=r&&M[i][c]){u64 f=M[i][c]; for(int j=0;j<=nu;j++) M[i][j]=sub(M[i][j],mul(f,M[r][j]));}
    piv[c]=r; r++;}
  for(int i=r;i<nr;i++) if(M[i][nu]) return 0;
  for(int c=0;c<nu;c++){ if(piv[c]<0) return -1; sol[c]=M[piv[c]][nu]; } // require unique solution
  return 1;}
typedef struct {long cn,cd; int t,e;} PF; // (cn/cd + t k)_n ^ e
static u64 PN[NPTS],PK[NPTS];
int main(int argc,char**argv){
  int fam=atoi(argv[1]); u64 z=fr(atol(argv[2]),atol(argv[3])); long a=atol(argv[4]), b=atol(argv[5]);
  int T=argc>6?atoi(argv[6]):2, dmax=argc>7?atoi(argv[7]):1;
  srand(4242); for(int p=0;p<NPTS;p++){PN[p]=((u64)rand()*1000003ULL+rand())%PR; PK[p]=((u64)rand()*999983ULL+rand())%PR;}
  long numc[3][2]; if(fam==54){long q[3][2]={{1,2},{1,3},{2,3}}; memcpy(numc,q,sizeof q);} else {long q[3][2]={{1,2},{1,2},{1,2}}; memcpy(numc,q,sizeof q);}
  long total=0,found=0; int W=2*T+1;
  for(int t0=0;t0<W;t0++) for(int t1=0;t1<W;t1++) for(int t2=0;t2<W;t2++)
  for(int u1=0;u1<W;u1++) for(int u2=u1;u2<W;u2++) for(int u3=u2;u3<W;u3++){
    if(fam==32 && !(t0<=t1&&t1<=t2)) continue;
    PF pf[6]; int np=0; int ts[3]={t0-T,t1-T,t2-T}, us[3]={u1-T,u2-T,u3-T};
    for(int i=0;i<3;i++){pf[np].cn=numc[i][0];pf[np].cd=numc[i][1];pf[np].t=ts[i];pf[np].e=1;np++;}
    for(int i=0;i<3;i++){pf[np].cn=1;pf[np].cd=1;pf[np].t=us[i];pf[np].e=-1;np++;}
    int allzero=1; for(int i=0;i<np;i++) if(pf[i].t) allzero=0; if(allzero) continue;
    // rho_n = prod (c+tk+n)^e ; rho_k = prod over factors of ratio (c+t(k+1))_n/(c+tk)_n
    // collect linear factors with multiplicity: numerator list and denominator list for rho_n and rho_k
    LF rnN[12],rnD[12],rkN[24],rkD[24]; int nrnN=0,nrnD=0,nrkN=0,nrkD=0;
    for(int i=0;i<np;i++){PF*f=&pf[i]; LF L={f->cn,f->cd,1,f->t};
      if(f->e>0) rnN[nrnN++]=L; else rnD[nrnD++]=L;
      // (c+t(k+1))_n/(c+tk)_n
      int t=f->t; if(t==0) continue;
      LF *Nn=(f->e>0)?rkN:rkD, *Dd=(f->e>0)?rkD:rkN; int *nN=(f->e>0)?&nrkN:&nrkD, *nD=(f->e>0)?&nrkD:&nrkN;
      if(t>0){ for(int j=0;j<t;j++){ LF x={f->cn+(long)j*f->cd,f->cd,1,t}; Nn[(*nN)++]=x; LF y={f->cn+(long)j*f->cd,f->cd,0,t}; Dd[(*nD)++]=y; } }
      else { int m=-t; for(int j=1;j<=m;j++){ LF x={f->cn-(long)j*f->cd,f->cd,0,t}; Nn[(*nN)++]=x; LF y={f->cn-(long)j*f->cd,f->cd,1,t}; Dd[(*nD)++]=y; } }
    }
    // Pr: rho_n denominators not vanishing at (-1,0); Qs: rho_k denominators not vanishing at (0,-1)
    LF Pr[12],Qs[24]; int r=0,s=0;
    for(int i=0;i<nrnD;i++) if(!lfzero(&rnD[i],-1,0)) Pr[r++]=rnD[i];
    for(int i=0;i<nrkD;i++) if(!lfzero(&rkD[i],0,-1)) Qs[s++]=rkD[i];
    for(int dU=0;dU<=dmax;dU++) for(int dV=0;dV<=dmax;dV++){
      int degU=r+dU, degV=s+dV; int nUm=(degU+1)*(degU+2)/2, nVm=(degV+1)*(degV+2)/2;
      int nu=1+2*nUm+nVm; if(nu>MAXU) continue; int npts=nu+12; if(npts>NPTS) npts=NPTS;
      int UI[64],UJ[64],VI[64],VJ[64]; {int m=0; for(int i=0;i<=degU;i++) for(int j=0;j<=degU-i;j++){UI[m]=i;UJ[m]=j;m++;}}
      {int m=0; for(int i=0;i<=degV;i++) for(int j=0;j<=degV-i;j++){VI[m]=i;VJ[m]=j;m++;}}
      int nr=0;
      for(int p=0;p<npts;p++){u64 n=PN[p],k=PK[p],k1=add(k,1),n1=add(n,1);
        u64 rn=1,rk=1,prk=1,prk1=1,pr0=1,qs=1,qs1=1; int bad=0;
        for(int i=0;i<nrnN;i++) rn=mul(rn,lfv(&rnN[i],n,k));
        {u64 d=1; for(int i=0;i<nrnD;i++) d=mul(d,lfv(&rnD[i],n,k)); if(!d){bad=1;} else rn=mul(rn,inv(d));}
        for(int i=0;i<nrkN;i++) rk=mul(rk,lfv(&rkN[i],n,k));
        {u64 d=1; for(int i=0;i<nrkD;i++) d=mul(d,lfv(&rkD[i],n,k)); if(!d){bad=1;} else rk=mul(rk,inv(d));}
        for(int i=0;i<r;i++){prk=mul(prk,lfv(&Pr[i],n,k)); prk1=mul(prk1,lfv(&Pr[i],n,k1)); pr0=mul(pr0,lfv(&Pr[i],n,0));}
        for(int i=0;i<s;i++){qs=mul(qs,lfv(&Qs[i],n,k)); qs1=mul(qs1,lfv(&Qs[i],n1,k));}
        if(bad||!prk||!prk1||!qs||!qs1) continue;
        u64 iprk=inv(prk),iprk1=inv(prk1),iqs=inv(qs),iqs1=inv(qs1);
        u64 ab=add(fl(a),mul(fl(b),n)); u64 *row=M[nr]; int c=0;
        // y * rk * [ab*pr0 + (k+1) U(n,k+1)]/Pr(n,k+1)  - [ab*pr0 + k U(n,k)]/Pr(n,k) - z rn (n+1) V(n+1,k)/Qs(n+1,k) + n V(n,k)/Qs(n,k) = 0
        row[c++]=mul(mul(rk,mul(ab,pr0)),iprk1);                        // coefficient of y
        for(int m=0;m<nUm;m++) row[c++]=mul(mul(rk,mul(k1,mul(pw(n,UI[m]),pw(k1,UJ[m])))),iprk1); // y*d_m
        for(int m=0;m<nUm;m++) row[c++]=sub(0,mul(mul(k,mul(pw(n,UI[m]),pw(k,UJ[m]))),iprk));   // d_m
        for(int m=0;m<nVm;m++){u64 t1=mul(mul(z,mul(rn,n1)),mul(mul(pw(n1,VI[m]),pw(k,VJ[m])),iqs1)); u64 t2=mul(n,mul(mul(pw(n,VI[m]),pw(k,VJ[m])),iqs)); row[c++]=sub(t2,t1);}
        row[c]=mul(mul(ab,pr0),iprk); // RHS: move the known  [ab*pr0]/Pr(n,k) term
        nr++; }
      total++;
      if(nr<nu+4) continue;
      u64 sol[MAXU]; int st=solve(nr,nu,sol); if(st!=1) continue;
      u64 y=sol[0]; if(!y) continue; int ok=1;
      for(int m=0;m<nUm;m++) if(sol[1+m]!=mul(y,sol[1+nUm+m])){ok=0;break;}
      if(!ok) continue;
      found++; printf("FOUND B:"); for(int i=0;i<np;i++) printf(" (%ld/%ld%+dk)_n^%d",pf[i].cn,pf[i].cd,pf[i].t,pf[i].e);
      printf("  r=%d s=%d degU=%d degV=%d y=%llu\n",r,s,degU,degV,(unsigned long long)y); fflush(stdout);
    }
  }
  fprintf(stderr,"tests %ld found %ld\n",total,found); return 0;}
