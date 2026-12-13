/* lawdata: for a sequence u_n defined by sum_{j=0}^{J} Q_j(n-j) u_{n-j} = 0 (Q_0(n) = s*n^3, deg Q_j <= 3),
   prints, for each prime 7 <= p <= PMAX (p not dividing zn*zd*A*D):
     p  chi_D(p)  S_p mod p^4  L(3-p,chi_D) mod p
   where S_p = sum_{n<p} (A + B n) u_n z^n, z = zn/zd.
   L(3-p,chi) = -B_{p-2,chi}/(p-2), with B_{p-2,chi} == S/(f p) mod p, S = sum_{a<=fp} chi(a) a^{p-2} mod p^2.
   usage: lawdata J q00 q01 q02 q03 q10 ... qJ3  zn zd A B D PMAX
   Part of the Apery-like survey (notes/apery_like_survey.md). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef __int128 i128; typedef uint64_t u64; typedef int64_t i64;
static u64 M;
static u64 md(i128 x){ i128 r=x% (i128)M; if(r<0) r+=M; return (u64)r; }
static u64 mul(u64 a,u64 b){ return (u64)(((u128)a*b)%M); }
static u64 pw(u64 a,u64 e){ u64 r=1%M; while(e){ if(e&1) r=mul(r,a); a=mul(a,a); e>>=1;} return r; }
static i64 egcd(i64 a,i64 b,i64*x,i64*y){ if(!b){*x=1;*y=0;return a;} i64 x1,y1; i64 g=egcd(b,a%b,&x1,&y1); *x=y1; *y=x1-(a/b)*y1; return g; }
static u64 inv(u64 a){ i64 x,y; egcd((i64)a,(i64)M,&x,&y); return md(x); }
static int kron(i64 D,i64 n){ /* Kronecker symbol (D/n), n>0 */
  int r=1; if(n==0) return (D==1||D==-1); 
  while(n%2==0){ n/=2; i64 d8=((D%8)+8)%8; if(d8%2==0) return 0; if(d8==3||d8==5) r=-r; }
  i64 a=D%n; if(a<0) a+=n; i64 b=n;
  while(a){ while(a%2==0){ a/=2; i64 b8=b%8; if(b8==3||b8==5) r=-r; } i64 t=a; a=b; b=t; if(a%4==3&&b%4==3) r=-r; a%=b; }
  return b==1? r:0; }
static int isprime(i64 n){ if(n<2) return 0; for(i64 d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
int main(int argc,char**argv){
  int J=atoi(argv[1]); i64 Q[8][4]; int k=2;
  for(int j=0;j<=J;j++) for(int e=0;e<4;e++) Q[j][e]=atoll(argv[k++]);
  i64 zn=atoll(argv[k++]), zd=atoll(argv[k++]), A=atoll(argv[k++]), B=atoll(argv[k++]), D=atoll(argv[k++]); i64 PMAX=atoll(argv[k++]);
  i64 f=D<0?-D:D;
  u64 *u=malloc(sizeof(u64)*(PMAX+5));
  for(i64 p=7;p<=PMAX;p++){
    if(!isprime(p)) continue;
    if(zn%p==0||zd%p==0||A%p==0||D%p==0) continue;
    M=(u64)p*p*p*p;
    u[0]=1;
    for(i64 n=1;n<p;n++){
      i128 acc=0;
      for(int j=1;j<=J;j++){ if(n-j<0) break; i64 x=n-j; i128 qv=Q[j][0]+Q[j][1]*x+Q[j][2]*x*x+(i128)Q[j][3]*x*x*x; acc+= (i128)md(qv)*u[n-j]; acc%=M; }
      i128 q0=Q[0][0]+Q[0][1]*n+Q[0][2]*n*n+(i128)Q[0][3]*n*n*n;
      u[n]=mul(md(-acc),inv(md(q0)));
    }
    u64 z=mul(md(zn),inv(md(zd))), t=1, S=0;
    for(i64 n=0;n<p;n++){ S=(S+mul(md(A+B*n),mul(u[n],t)))%M; t=mul(t,z); }
    /* L(3-p,chi) mod p */
    u64 M4=M; M=(u64)p*p; u64 SS=0;
    for(i64 a=1;a<=f*p;a++){ int c=kron(D,a); if(!c) continue; u64 v=pw((u64)(a%(i64)M),p-2); SS=(SS+(c>0?v:M-v))%M; }
    /* B = SS/(f p) mod p */
    if(SS%p){ M=M4; printf("%lld ERR\n",(long long)p); continue; }
    M=(u64)p; u64 Bk=mul((SS/p)%p, inv(f%p)); u64 L=mul(M-Bk, inv((u64)((p-2)%p)));
    M=M4;
    unsigned long long hi=(unsigned long long)(S>>0);
    printf("%lld %d %llu %llu\n",(long long)p,kron(D,p),(unsigned long long)S,(unsigned long long)L);
  }
  return 0; }
