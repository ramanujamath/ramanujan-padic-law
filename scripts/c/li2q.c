/* li2q PMIN PMAX m u1 v1 w1 [u2 v2 w2 ...] : for primes PMIN<=p<=PMAX prints p followed by, for each
   alpha=(u+v sqrt m)/w, the two components (a,b) of Li2_p(alpha)=sum_{k=1}^{p-1} alpha^k/k^2 in F_p[sqrt m]
   (or "x x" if alpha is not a p-adic unit). m=0 gives rational x=u/w (b=0). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef int64_t i64;
static int isprime(i64 n){ if(n<2) return 0; for(i64 d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
static i64 pw(i64 a,i64 e,i64 p){ i64 r=1; a%=p; if(a<0)a+=p; while(e){ if(e&1) r=r*a%p; a=a*a%p; e>>=1;} return r; }
int main(int argc,char**argv){
  i64 PMIN=atoll(argv[1]),PMAX=atoll(argv[2]),m=atoll(argv[3]); int n=(argc-4)/3;
  i64 *U=malloc(8*n),*V=malloc(8*n),*W=malloc(8*n);
  for(int j=0;j<n;j++){ U[j]=atoll(argv[4+3*j]); V[j]=atoll(argv[5+3*j]); W[j]=atoll(argv[6+3*j]); }
  for(i64 p=PMIN;p<=PMAX;p++){ if(!isprime(p)) continue;
    i64 *iv=malloc(8*p); iv[1]=1; for(i64 k=2;k<p;k++) iv[k]=(p-(p/k)*iv[p%k]%p)%p;
    for(i64 k=1;k<p;k++) iv[k]=iv[k]*iv[k]%p;
    printf("%lld",(long long)p);
    i64 mm=((m%p)+p)%p;
    for(int j=0;j<n;j++){
      i64 N=((U[j]%p)*(U[j]%p)%p - mm*((V[j]%p)*(V[j]%p)%p)%p + 2*p*p)%p;
      if(W[j]%p==0 || N==0){ printf(" x x"); continue; }
      i64 wi=pw(W[j],p-2,p); i64 x0=((U[j]%p+p)%p)*wi%p, x1=((V[j]%p+p)%p)*wi%p;
      i64 t0=1,t1=0,a=0,b=0;
      for(i64 k=1;k<p;k++){ i64 n0=(t0*x0 + mm*(t1*x1%p))%p, n1=(t0*x1+t1*x0)%p; t0=n0; t1=n1; a=(a+t0*iv[k])%p; b=(b+t1*iv[k])%p; }
      printf(" %lld %lld",(long long)a,(long long)b);
    }
    printf("\n"); free(iv); }
}
