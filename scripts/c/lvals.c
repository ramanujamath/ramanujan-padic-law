/* lvals D PMAX : prints p and L(3-p,chi_D) mod p (= -B_{p-2,chi}/(p-2)) for primes 7<=p<=PMAX, p not dividing D.
   Uses B_{p-2,chi} == S/(f p) (mod p), S = sum_{a<=fp} chi(a) a^{p-2} mod p^2.  For even chi this gives instead
   L(2-p,chi)-type data when called with k = p-1 (option 'even'): S = sum chi(a) a^{p-1}, B_{p-1,chi} == S/(f p) mod p. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef int64_t i64;
static u64 M;
static u64 mul(u64 a,u64 b){ return (u64)(((u128)a*b)%M); }
static u64 pw(u64 a,u64 e){ u64 r=1%M; while(e){ if(e&1) r=mul(r,a); a=mul(a,a); e>>=1;} return r; }
static int kron(i64 D,i64 n){ int r=1; while(n%2==0){ n/=2; i64 d8=((D%8)+8)%8; if(d8%2==0) return 0; if(d8==3||d8==5) r=-r; }
  i64 a=D%n; if(a<0) a+=n; i64 b=n; while(a){ while(a%2==0){ a/=2; i64 b8=b%8; if(b8==3||b8==5) r=-r; } i64 t=a; a=b; b=t; if(a%4==3&&b%4==3) r=-r; a%=b; } return b==1? r:0; }
static int isprime(i64 n){ if(n<2) return 0; for(i64 d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
static i64 inv(i64 a,i64 m){ i64 t=0,nt=1,r=m,nr=((a%m)+m)%m; while(nr){ i64 q=r/nr,tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp;} return (t%m+m)%m; }
int main(int argc,char**argv){
  i64 D=atoll(argv[1]), PMAX=atoll(argv[2]); int even=argc>3 && !strcmp(argv[3],"even"); i64 f=D<0?-D:D;
  for(i64 p=7;p<=PMAX;p++){ if(!isprime(p)||D%p==0) continue;
    M=(u64)p*p; u64 S=0; i64 k= even? p-1 : p-2;
    for(i64 a=1;a<=f*p;a++){ int c=kron(D,a); if(!c) continue; u64 v=pw((u64)(a%(i64)M),k); S=(S+(c>0?v:M-v))%M; }
    if(S%p){ printf("%lld ERR\n",(long long)p); continue; }
    i64 Bk=(i64)((S/p)%p)*inv(f%p,p)%p;          /* B_{k,chi} mod p */
    i64 L=( (p-Bk)%p )*inv(k%p,p)%p;             /* -B_k/k */
    printf("%lld %lld\n",(long long)p,(long long)L);
  }
}
