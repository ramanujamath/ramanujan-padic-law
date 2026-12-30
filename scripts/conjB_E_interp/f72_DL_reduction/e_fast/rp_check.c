/* rp_check.c -- (E) for (17,6,72) at a prime p, via one exact congruence modulo p.

   THE OPEN STATEMENT (sec/digits.tex).  For p >= 11, (E) for (17,6,72) at p follows from (DL_p) (Prop. EfromDL),
   and Thm f72DLred gives (DL_p) with M_p = p-1 from (C0)--(C3) at p and (G_{p,j}) for j < p.
   * (G_{p,j}): its v^0, v^1, v^2 coefficients are Thm DL6A; its v^3 coefficient is the Lucas law for p^3 E_{jp}
     of obs:interp1767, proved for every 1 <= j < p given (b) (Thm Elawall), and (b) is proved (Thm bproved).
   * (C0)--(C3): together with the logarithmic congruence they span the same space as the closed forms (a)--(e)
     of obs:f72Cclosed (exact linear algebra, closed_forms.py); their digits below p^3 are Thm f72Clow.
     (a) is cor:aproved, (b) thm:bproved, (c) thm:Sproved, (d) thm:dfromM.  Only (e) is open.
   * (e) at p is equivalent (cor:eR, from prop:eQ, prop:ivproved, prop:W3, thm:f72Clow(3)) to
         R_p = sum_{k=0}^{p-2} (-1)^k H_{k+1} ( y'_k/(k+1) - f_k/(k+1)^2 )  ==  (13/8) B_{p-3} - 9 q_p(2)^3   (mod p),
     where f_k are the Franel numbers and y'_k = d/dw rho^6A_k(w) at w = 0, rho^6A the solution of
         (k+w)^2 y_k = (7(k+w)(k-1+w)+2) y_{k-1} + 8(k-1+w)^2 y_{k-2},   y_0 = 1, y_{-1} = 0.
   So the R_p congruence at p implies (E) for (17,6,72) at p (cor:Efrome).  The one-binomial form (rem:Ronebinom)
   rewrites R_p but does not evaluate it; no proof for all p is known.  Before this script (E) was checked
   below 10^4 by the direct computation of (DL_p), and (e) below 5000.

   WHAT THIS PROGRAM DOES.  For each prime lo <= p < hi it computes R_p exactly in Z/p (all quantities are
   p-integral: denominators k^2, k+1 <= p-1), B_{p-3} mod p from H^(3)_{(p-1)/2} == -2 B_{p-3} (mod p), and
   q_p(2) from 2^{p-1} mod p^2 (128-bit), and compares.  Inverses mod p by the recurrence inv[i] = -(p div i) inv[p mod i];
   multiplications by Barrett reduction.  O(p) per prime; OpenMP over primes.
   Cross-checks: R_p, B, q2 agree with an independent Python computation and with e_pieces.py at small p;
   B agrees with H_{p-1} == -p^2 B_{p-3}/3 (mod p^3) at p = 10007, 99991.
   Usage: rp_check lo hi [verbose]   (prints failures, the count, and per-prime R_p, B, q2 if verbose)
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 pw(u64 b,u64 e,u64 m){u128 r=1,x=b%m;while(e){if(e&1)r=r*x%m;x=x*x%m;e>>=1;}return (u64)r;}
int main(int argc,char**argv){
  u64 lo=atoll(argv[1]),hi=atoll(argv[2]); int verb=argc>3?atoi(argv[3]):0;
  if(lo<11)lo=11;
  char*comp=calloc(hi+1,1); for(u64 i=2;i*i<=hi;i++) if(!comp[i]) for(u64 j=i*i;j<=hi;j+=i) comp[j]=1;
  u64 np=0; u64*pr=malloc(sizeof(u64)*(hi/2+10)); for(u64 p=lo;p<hi;p++) if(!comp[p]) pr[np++]=p;
  long nok=0,nbad=0;
  #pragma omp parallel reduction(+:nok,nbad)
  {
    u64 *inv=malloc(sizeof(u64)*(hi+2));
    #pragma omp for schedule(dynamic,1)
    for(long t=np-1;t>=0;t--){
      u64 p=pr[t]; const u64 bm=(u64)(((u128)1<<64)/p) /* p odd, not a power of 2 */;
#define MR(x) ({u64 _x=(x); u64 _q=(u64)(((u128)_x*bm)>>64); u64 _r=_x-_q*p; _r>=p?_r-p:_r;})
      inv[1]=1;
      for(u64 i=2;i<p;i++){u64 qq=p/i; inv[i]=p-MR(qq*inv[p-qq*i]);}
      u64 h3=0; for(u64 k=1;k<=(p-1)/2;k++){u64 v=inv[k]; h3+=MR(MR(v*v)*v); if(h3>=p)h3-=p;}
      u64 B=MR((p-h3)%p*inv[2]);
      u64 p2=p*p; u64 t2=pw(2,p-1,p2); u64 q2=((t2+p2-1)%p2)/p%p;
      u64 fm2=0,fm1=1,ym2=0,ym1=0,H=1,R=p-1;
      u64 a=2; /* a_k = 7k(k-1)+2 mod p, updated by a_{k+1}=a_k+14k */
      u64 km1sq=0; /* (k-1)^2 mod p */
      for(u64 k=1;k<=p-2;k++){
        if(k>1){ a+=14*(k-1)%p; a=MR(a); km1sq=MR(km1sq+2*(k-1)-1); }
        u64 ad=MR(7*(2*k-1)), b=MR(8*km1sq), bd=MR(16*(k-1));
        u64 ik=inv[k], ik2=MR(ik*ik);
        u64 f=MR(MR(a*fm1)+MR(b*fm2))*1; f=MR(f*ik2);
        u64 num=MR(a*ym1)+MR(ad*fm1)+MR(b*ym2)+MR(bd*fm2)+(p-MR(MR(2*k)*f));
        u64 y=MR(MR(num)*ik2);
        u64 i1=inv[k+1]; H+=i1; if(H>=p)H-=p;
        u64 term=MR(MR(y*i1+p*p-MR(f*i1)*i1)*H);
        if(k&1){R+=p-term;} else {R+=term;} if(R>=p)R-=p;
        fm2=fm1; fm1=f; ym2=ym1; ym1=y;
      }
      u64 rhs=(13*B%p*inv[8]%p + p - 9*(q2*q2%p*q2%p)%p)%p;
      if(R==rhs) nok++; else { nbad++;
        #pragma omp critical
        printf("FAIL p=%lu R=%lu rhs=%lu\n",(unsigned long)p,(unsigned long)R,(unsigned long)rhs); }
      if(verb){
        #pragma omp critical
        printf("p=%lu R=%lu B=%lu q2=%lu\n",(unsigned long)p,(unsigned long)R,(unsigned long)B,(unsigned long)q2);}
    }
    free(inv);
  }
  printf("primes %lu<=p<%lu: %ld hold, %ld fail\n",(unsigned long)lo,(unsigned long)hi,nok,nbad);
  return nbad?1:0;
}
