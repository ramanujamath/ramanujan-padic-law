/* Microscope deformation search for L8 at z = 1/64 (1+6n, y = 1/4), micro form (G64):
 *   g(eps) = 1/2 sum_{1<=m<=n<=h, m==n mod 2} H_n(eps) * f_m(eps)/(m+eps)^2 * 16^r ((m+1+eps)/2)_r^2/((m+2+eps)/2)_r^2,  r=(n-m)/2,
 *   H_n = 4^{-n} (1/2+eps)_n/(1+eps)_n y^n [ (A+B(n+eps))(1-y)^{h-n} + B(n+eps+1/2) y (1-y)^{h-n-1} ],
 *   f_m = (-4)^{m-1} (1+eps)_{m-1}/(m-1)!,  eps = -(h+1/2).
 * Groups (each eps -> lam*eps at the endpoint u=0, lam = 1-m_i):
 *   0 (1/2+e)_n  1 (1+e)_n [den]  2 linear factors  3 (1+e)_{m-1}  4,5 the two 1/(m+e)  6,7 two ((m+1+e)/2)_r  8,9 two ((m+2+e)/2)_r [den]
 * Build: gcc -O3 -march=native -fopenmp -o micro64 micro64.c ; Run: ./micro64 [NH=22] [DEG1=6] [DEG2=4] [NL=3] [LOFF=0]
 */
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>
typedef unsigned long long u64; typedef __uint128_t u128;
static const u64 P=2305843009213693951ULL;
static inline u64 addm(u64 a,u64 b){u64 s=a+b;return s>=P?s-P:s;}
static inline u64 subm(u64 a,u64 b){return a>=b?a-b:a+P-b;}
static inline u64 mulm(u64 a,u64 b){u128 z=(u128)a*b;u64 s=(u64)(z&P)+(u64)(z>>61);return s>=P?s-P:s;}
static u64 powm(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mulm(r,a);a=mulm(a,a);e>>=1;}return r;}
static inline u64 invm(u64 a){return powm(a,P-2);}
static inline u64 fromll(long long x){return x>=0?(u64)x%P:P-((u64)(-x)%P);}
static inline u64 frac(long long a,long long b){return mulm(fromll(a),invm(fromll(b)));}
static u64 pochm(u64 a,int n){u64 r=1;for(int t=0;t<n;t++)r=mulm(r,addm(a,fromll(t)));return r;}
#define MAXH 40
static int NH=22,DEG1=6,DEG2=4,NL=3,LOFF=0;
static int eval(int h,const int*lam,u64*out){
  u64 e[10]; for(int i=0;i<10;i++) e[i]=frac(-(long long)lam[i]*(2*h+1),2);
  u64 A=1,B=6,y=frac(1,4),omy=frac(3,4),half=frac(1,2),i4=frac(1,4);
  u64 S=0;
  for(int n=1;n<=h;n++){
    u64 den=pochm(addm(1,e[1]),n); if(!den) return 0;
    u64 Hn=mulm(mulm(powm(i4,n),pochm(addm(half,e[0]),n)),mulm(invm(den),powm(y,n)));
    u64 lin=addm(mulm(addm(A,mulm(B,addm(fromll(n),e[2]))),powm(omy,h-n)), (h-n-1>=0)?mulm(mulm(B,addm(addm(fromll(n),e[2]),half)),mulm(y,powm(omy,h-n-1))):0);
    Hn=mulm(Hn,lin);
    for(int m=n;m>=1;m-=2){
      int r=(n-m)/2;
      u64 fm=mulm(fromll((m-1)%2?-1:1),powm(4,m-1)); /* (-4)^{m-1} */
      u64 fac=1; for(int i=1;i<m;i++) fac=mulm(fac,fromll(i));
      fm=mulm(fm,mulm(pochm(addm(1,e[3]),m-1),invm(fac)));
      u64 d45=mulm(addm(fromll(m),e[4]),addm(fromll(m),e[5])); if(!d45) return 0;
      u64 num=mulm(pochm(mulm(addm(fromll(m+1),e[6]),half),r),pochm(mulm(addm(fromll(m+1),e[7]),half),r));
      u64 dd=mulm(pochm(mulm(addm(fromll(m+2),e[8]),half),r),pochm(mulm(addm(fromll(m+2),e[9]),half),r)); if(!dd) return 0;
      u64 t=mulm(mulm(fm,invm(d45)),mulm(mulm(powm(16,r),num),invm(dd)));
      S=addm(S,mulm(Hn,t));
    }
  }
  *out=mulm(S,half); return 1;
}
static int hasrec(const u64*G,int n,int r,int d){
  int cols=(r+1)*(d+1),rows=n-r; if(rows<cols+3) return -1;
  u64 M[64][64];
  for(int i=0;i<rows;i++){int h=i+1;for(int t=0;t<=r;t++){u64 hp=1;for(int k=0;k<=d;k++){M[i][t*(d+1)+k]=mulm(hp,G[i+t]);hp=mulm(hp,fromll(h));}}}
  int rank=0;
  for(int c=0;c<cols&&rank<rows;c++){int piv=-1;for(int i=rank;i<rows;i++) if(M[i][c]){piv=i;break;} if(piv<0) continue;
    for(int cc=0;cc<cols;cc++){u64 tmp=M[rank][cc];M[rank][cc]=M[piv][cc];M[piv][cc]=tmp;}
    u64 iv=invm(M[rank][c]); for(int cc=0;cc<cols;cc++) M[rank][cc]=mulm(M[rank][cc],iv);
    for(int i=0;i<rows;i++) if(i!=rank&&M[i][c]){u64 f=M[i][c];for(int cc=0;cc<cols;cc++) M[i][cc]=subm(M[i][cc],mulm(f,M[rank][cc]));}
    rank++;}
  return rank<cols;
}
int main(int argc,char**argv){
  if(argc>1)NH=atoi(argv[1]); if(argc>2)DEG1=atoi(argv[2]); if(argc>3)DEG2=atoi(argv[3]); if(argc>5){NL=atoi(argv[4]);LOFF=atoi(argv[5]);}
  if(argc>6){ /* self-test: print g(eps) for lam all 1 */ int lam[10];for(int i=0;i<10;i++)lam[i]=1; for(int h=5;h<=8;h++){u64 v;eval(h,lam,&v);printf("%d %llu\n",h,v);} return 0; }
  long total=1; for(int i=0;i<10;i++) total*=NL;
  long hits=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:hits)
  for(long c=0;c<total;c++){
    int lam[10]; long x=c; for(int i=0;i<10;i++){lam[i]=LOFF+(int)(x%NL);x/=NL;}
    if(!(lam[4]<=lam[5]&&lam[6]<=lam[7]&&lam[8]<=lam[9])) continue;
    u64 G[MAXH]; int ok=1;
    for(int h=1;h<=NH;h++) if(!eval(h,lam,&G[h-1])){ok=0;break;}
    if(!ok) continue;
    int z=1; for(int i=0;i<NH;i++) if(G[i]){z=0;break;} if(z) continue;
    int hy=hasrec(G,NH,1,DEG1), r2=hasrec(G,NH,2,DEG2);
    if(hy==1||r2==1){
      #pragma omp critical
      { printf("%s lam(u=0)=",hy==1?"HYP":"ORD2"); for(int i=0;i<10;i++) printf("%d ",lam[i]); printf("\n"); fflush(stdout);} hits++; }
  }
  fprintf(stderr,"done; hits %ld\n",hits); return 0;
}
