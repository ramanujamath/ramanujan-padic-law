/* Microscope search for L8 at 1/64 on the Ramanujan form (prop:L8micro64R):
 *   g(eps) = -2 (3/4)^h sum_{m>=1, r>=0, m+2r<=h} (-1)^m m (1/2+eps)_m / (m! 3^m 8 (m+eps)^3)
 *            * (c+1/4)_r (c)_r (c+1/2)_r / (c+3/4)_r^3 * (8r+8c-1)/9^r,   c = (m+eps+1/2)/2,  eps = -(h+1/2).
 * Groups (eps -> lam*eps at u=0): 0 (1/2+e)_m, 1-3 the three 1/(m+e), 4 (c+1/4)_r, 5 (c)_r, 6 (c+1/2)_r,
 *   7-9 the three (c+3/4)_r [den], 10 the linear factor.
 * Build: gcc -O3 -march=native -fopenmp -o micro64R micro64R.c ; Run: ./micro64R NH DEG1 DEG2 NL LOFF [test]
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
#define NG 11
static int NH=22,DEG1=6,DEG2=4,NL=3,LOFF=0;
static int eval(int h,const int*lam,u64*out){
  u64 e[NG]; for(int i=0;i<NG;i++) e[i]=frac(-(long long)lam[i]*(2*h+1),2);
  u64 half=frac(1,2),q=frac(1,4),t3=frac(3,4),i9=frac(1,9),i3=frac(1,3);
  u64 S=0; u64 fact=1;
  for(int m=1;m<=h;m++){
    fact=mulm(fact,fromll(m));
    u64 d=mulm(mulm(addm(fromll(m),e[1]),addm(fromll(m),e[2])),addm(fromll(m),e[3])); if(!d) return 0;
    u64 X=mulm(mulm(fromll((m&1)?-m:m),pochm(addm(half,e[0]),m)),invm(mulm(mulm(fact,powm(3,m)),mulm(8,d))));
    for(int r=0;m+2*r<=h;r++){
      u64 c[NG]; for(int g=4;g<NG;g++) c[g]=mulm(addm(addm(fromll(m),e[g]),half),half);
      u64 den=mulm(mulm(pochm(addm(c[7],t3),r),pochm(addm(c[8],t3),r)),pochm(addm(c[9],t3),r)); if(!den) return 0;
      u64 F=mulm(mulm(pochm(addm(c[4],q),r),pochm(c[5],r)),pochm(addm(c[6],half),r));
      F=mulm(F,mulm(invm(den),mulm(subm(addm(fromll(8*r),mulm(8,c[10])),1),powm(i9,r))));
      S=addm(S,mulm(X,F));
    }
  }
  *out=mulm(S,mulm(fromll(-2),powm(t3,h))); return 1;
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
  if(argc>6){int lam[NG];for(int i=0;i<NG;i++)lam[i]=1;for(int h=5;h<=8;h++){u64 v;eval(h,lam,&v);printf("%d %llu\n",h,v);}return 0;}
  long total=1; for(int i=0;i<NG;i++) total*=NL;
  long hits=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:hits)
  for(long cc=0;cc<total;cc++){
    int lam[NG]; long x=cc; for(int i=0;i<NG;i++){lam[i]=LOFF+(int)(x%NL);x/=NL;}
    if(!(lam[1]<=lam[2]&&lam[2]<=lam[3]&&lam[7]<=lam[8]&&lam[8]<=lam[9])) continue;
    u64 G[MAXH]; int ok=1;
    for(int h=1;h<=NH;h++) if(!eval(h,lam,&G[h-1])){ok=0;break;}
    if(!ok) continue;
    int z=1; for(int i=0;i<NH;i++) if(G[i]){z=0;break;} if(z) continue;
    int hy=hasrec(G,NH,1,DEG1), r2=hasrec(G,NH,2,DEG2);
    if(hy==1||r2==1){
      #pragma omp critical
      { printf("%s lam(u=0)=",hy==1?"HYP":"ORD2"); for(int i=0;i<NG;i++) printf("%d ",lam[i]); printf("\n"); fflush(stdout);} hits++; }
  }
  fprintf(stderr,"done; hits %ld\n",hits); return 0;
}
