/* Deformation ("microscope") search for (H_z) at Leg54, z = 1/8748, series 17+160n.
 * Proposition prop:legmicro: g(eps), eps = -p/2 = -(h+1/2), is the double sum
 *   G(h) = (1-p)(80/81)^h sum_{1<=j<=k<=h} w0^k (alpha+beta(k+eps)) 108^k (1/2+eps)_k (1/3+eps+j)_{k-j} (2/3+eps+j)_{k-j}
 *          * (1+eps)_{j-1}^3 / ((1+eps)_k^3 (j-1)! (1/2+eps)) * (-1/108),
 * with w0 = -1/8640, alpha = A - 54 B w0, beta = B(1 - 108 w0).  Each occurrence of eps is a group i; in the deformation
 * the group carries eps_i = (1 + m_i(2u-1)) eps, m_i in {-1,0,1}; u = 1/2 gives G(h).  For every assignment we compute
 * the endpoint u = 0 (eps_i = (1-m_i) eps) for h = 1..NH modulo P = 2^61-1 and test it for a first-order (hypergeometric)
 * recurrence (deg <= DEG1) and an order-2 recurrence (deg <= DEG2).  Groups (10):
 *   0: (1/2+e)_k [numerator]   1: (1/3+e+j)_{k-j}   2: (2/3+e+j)_{k-j}   3,4,5: (1+e)_{j-1} (numerator, three copies)
 *   6,7,8: (1+e)_k (denominator, three copies)     9: 1/(1/2+e)        and the linear factor uses group 0's eps.
 * Build: gcc -O3 -march=native -fopenmp -o micro8748 micro8748.c ;  Run: ./micro8748 [NH=22] [DEG1=6] [DEG2=4]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
typedef unsigned long long u64; typedef __uint128_t u128;
static const u64 P = 2305843009213693951ULL;
static inline u64 addm(u64 a, u64 b){u64 s=a+b;return s>=P?s-P:s;}
static inline u64 subm(u64 a, u64 b){return a>=b?a-b:a+P-b;}
static inline u64 mulm(u64 a, u64 b){u128 z=(u128)a*b;u64 s=(u64)(z&P)+(u64)(z>>61);return s>=P?s-P:s;}
static u64 powm(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mulm(r,a);a=mulm(a,a);e>>=1;}return r;}
static inline u64 invm(u64 a){return powm(a,P-2);}
static inline u64 fromll(long long x){return x>=0?(u64)x%P:P-((u64)(-x)%P);}
static inline u64 frac(long long a,long long b){return mulm(fromll(a),invm(fromll(b)));}
#define MAXH 40
static int NH=22, DEG1=6, DEG2=4;
/* eps value for multiplier lam (eps_i = lam * eps, lam in {0,1,2}) at h: eps = -(2h+1)/2 */
static int NL=3, LOFF=0;   /* lam ranges over LOFF..LOFF+NL-1 */
static u64 epsv(int lam,int h){ return frac(-(long long)lam*(2*h+1),2); }
/* poch(a, n) mod P with a given mod P */
static u64 pochm(u64 a,int n){u64 r=1;for(int t=0;t<n;t++)r=mulm(r,addm(a,fromll(t)));return r;}
/* endpoint value G(h) for lambdas lam[10] (each 0,1,2 = 1-m) */
static int eval(int h,const int *lam,u64 *out){
  u64 e[11]; for(int i=0;i<11;i++) e[i]=epsv(lam[i],h);
  u64 w0=frac(-1,8640), A=fromll(17), B=fromll(160);
  u64 alpha=subm(A,mulm(fromll(54),mulm(B,w0))), beta=mulm(B,subm(1,mulm(fromll(108),w0)));
  u64 half=frac(1,2), third=frac(1,3), twoth=frac(2,3);
  u64 d9=addm(half,e[9]); if(d9==0) return 0;
  u64 S=0;
  for(int k=1;k<=h;k++){
    u64 den=mulm(mulm(pochm(addm(1,e[6]),k),pochm(addm(1,e[7]),k)),pochm(addm(1,e[8]),k));
    if(den==0) return 0;
    u64 ak=mulm(mulm(powm(w0,k),addm(alpha,mulm(beta,addm(fromll(k),e[10])))),mulm(powm(fromll(108),k),pochm(addm(half,e[0]),k)));
    ak=mulm(ak,invm(den));
    for(int j=1;j<=k;j++){
      u64 t=mulm(pochm(addm(addm(third,e[1]),fromll(j)),k-j),pochm(addm(addm(twoth,e[2]),fromll(j)),k-j));
      t=mulm(t,mulm(mulm(pochm(addm(1,e[3]),j-1),pochm(addm(1,e[4]),j-1)),pochm(addm(1,e[5]),j-1)));
      u64 jf=1; for(int i=1;i<j;i++) jf=mulm(jf,fromll(i));
      t=mulm(t,invm(jf));
      S=addm(S,mulm(ak,t));
    }
  }
  S=mulm(S,invm(mulm(d9,fromll(-108)))) ;
  S=mulm(S,mulm(fromll(-2*h),powm(frac(80,81),h)));   /* (1-p) = -2h */
  *out=S; return 1;
}
/* rank-based recurrence test: does G satisfy sum_{t=0}^{r} P_t(h) G(h+t) = 0 with deg P_t <= d, nontrivially? */
static int hasrec(const u64 *G,int n,int r,int d){
  int cols=(r+1)*(d+1), rows=n-r; if(rows<cols+3) return -1;
  static __thread u64 M[64][64];
  for(int i=0;i<rows;i++){int h=i+1;for(int t=0;t<=r;t++){u64 hp=1;for(int e=0;e<=d;e++){M[i][t*(d+1)+e]=mulm(hp,G[i+t]);hp=mulm(hp,fromll(h));}}}
  int rank=0;
  for(int c=0;c<cols&&rank<rows;c++){int piv=-1;for(int i=rank;i<rows;i++) if(M[i][c]){piv=i;break;} if(piv<0) continue;
    for(int cc=0;cc<cols;cc++){u64 tmp=M[rank][cc];M[rank][cc]=M[piv][cc];M[piv][cc]=tmp;}
    u64 iv=invm(M[rank][c]); for(int cc=0;cc<cols;cc++) M[rank][cc]=mulm(M[rank][cc],iv);
    for(int i=0;i<rows;i++) if(i!=rank&&M[i][c]){u64 f=M[i][c];for(int cc=0;cc<cols;cc++) M[i][cc]=subm(M[i][cc],mulm(f,M[rank][cc]));}
    rank++; }
  return rank<cols;
}
int main(int argc,char**argv){
  if(argc>1)NH=atoi(argv[1]); if(argc>2)DEG1=atoi(argv[2]); if(argc>3)DEG2=atoi(argv[3]);
  if(argc>4){NL=atoi(argv[4]);LOFF=atoi(argv[5]);}
  long total=1; for(int i=0;i<10;i++) total*=NL; total*=3;
  long hits=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:hits)
  for(long c=0;c<total;c++){
    int lam[11]; long x=c; for(int i=0;i<10;i++){lam[i]=LOFF+(int)(x%NL);x/=NL;} lam[10]=(int)(x%3);
    /* canonical order inside the interchangeable copies (3,4,5) and (6,7,8) */
    if(!(lam[3]<=lam[4]&&lam[4]<=lam[5]&&lam[6]<=lam[7]&&lam[7]<=lam[8])) continue;
    u64 G[MAXH]; int ok=1;
    for(int h=1;h<=NH;h++) if(!eval(h,lam,&G[h-1])){ok=0;break;}
    if(!ok) continue;
    int allzero=1; for(int i=0;i<NH;i++) if(G[i]){allzero=0;break;} if(allzero) continue;
    int hyp=hasrec(G,NH,1,DEG1), r2=hasrec(G,NH,2,DEG2);
    if(hyp==1||r2==1){
      #pragma omp critical
      { printf("%s lam(u=0)=",hyp==1?"HYP":"ORD2"); for(int i=0;i<11;i++) printf("%d",lam[i]); printf("  (m_i=1-lam)\n"); fflush(stdout);}
      hits++;
    }
  }
  fprintf(stderr,"done; hits %ld\n",hits);
  return 0;
}
