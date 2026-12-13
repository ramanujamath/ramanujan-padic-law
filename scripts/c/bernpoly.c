/* bernpoly PMAX : for primes 200<p<=PMAX prints
   p  B_{p-3} mod p  then B_{p-2}(a/m) mod p for (m,a) in the list below (a<m, gcd(a,m)=1, a<=m/2), then B_{p-3}(a/m).
   Bernoulli numbers mod p by the recurrence sum_{j<n} C(n+1,j) B_j = -(n+1) B_n (O(p^2)). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef int64_t i64;
static i64 P;
static i64 mulm(i64 a,i64 b){ return (i64)((__int128)a*b%P); }
static i64 pw(i64 a,i64 e){ i64 r=1; a%=P; if(a<0)a+=P; while(e){ if(e&1) r=mulm(r,a); a=mulm(a,a); e>>=1;} return r; }
static i64 inv(i64 a){ return pw(a,P-2); }
static int isprime(i64 n){ if(n<2) return 0; for(i64 d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
static i64 gcd(i64 a,i64 b){ while(b){ i64 t=a%b; a=b; b=t;} return a; }
int main(int argc,char**argv){
  i64 PMAX=atoll(argv[1]);
  int ms[]={3,4,5,6,8,10,12}; int nm=7;
  for(i64 p=211;p<=PMAX;p++){ if(!isprime(p)) continue; P=p;
    i64 *B=malloc(sizeof(i64)*(p+1)); i64 *C=malloc(sizeof(i64)*(p+2)); i64 *fact=malloc(sizeof(i64)*(p+2)), *ifact=malloc(sizeof(i64)*(p+2));
    fact[0]=1; for(i64 i=1;i<=p-1;i++) fact[i]=mulm(fact[i-1],i);
    ifact[p-1]=inv(fact[p-1]); for(i64 i=p-1;i>0;i--) ifact[i-1]=mulm(ifact[i],i);
    /* B_n for n <= p-2 using  B_n = -1/(n+1) sum_{j<n} C(n+1,j) B_j ; C(n+1,j) with n+1 <= p-1 fine */
    B[0]=1;
    for(i64 n=1;n<=p-2;n++){ i64 s=0; for(i64 j=0;j<n;j++){ if(j>1 && (j&1)) continue; i64 c=mulm(fact[n+1],mulm(ifact[j],ifact[n+1-j])); s=(s+mulm(c,B[j]))%P; } B[n]=mulm(P-s,inv(n+1)); }
    printf("%lld %lld",(long long)p,(long long)B[p-3]);
    for(int kk=0;kk<2;kk++){ i64 k = kk==0? p-2 : p-3;
      for(int t=0;t<nm;t++){ int m=ms[t]; for(int a=1;2*a<=m;a++){ if(gcd(a,m)!=1) continue;
        i64 x=mulm(a,inv(m)); i64 s=0; i64 xp=1; /* sum_j C(k,j) B_j x^{k-j} */
        i64 *xpow=malloc(sizeof(i64)*(k+1)); xpow[0]=1; for(i64 i=1;i<=k;i++) xpow[i]=mulm(xpow[i-1],x);
        for(i64 j=0;j<=k;j++){ if(j>1&&(j&1)) continue; i64 c=mulm(fact[k],mulm(ifact[j],ifact[k-j])); s=(s+mulm(c,mulm(B[j],xpow[k-j])))%P; }
        free(xpow); printf(" %lld",(long long)s); } } }
    printf("\n"); fflush(stdout); free(B); free(C); free(fact); free(ifact); }
}
