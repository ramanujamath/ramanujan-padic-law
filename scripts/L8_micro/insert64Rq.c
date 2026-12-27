/* Insertion search for L8 at 1/64 on the Ramanujan form (prop:L8micro64R), as in Observation obs:leg576microscope:
 * multiply the summand t(m,r) of g(eps) by up to NF factors ((a+mu(2u-1)p/2)_L/(a)_L)^{+-1}, equal to 1 at u=1/2,
 * with a in {1/2,1,3/2}, mu in {+-1,+-2}, L in {m, m-1, r, 2r, m+r, m+2r, h-m, h-m-2r, h-m-r, h-r}.
 * At u=0 the factor is (a - mu x)_L/(a)_L, x = h+1/2.  Endpoints tested for order-2 (deg<=DEG2) and hypergeometric (deg<=DEG1)
 * recurrences in h <= NH.  The factors are p-integral for m+2r <= h (no p among a+i, i < p-1, for these a).
 * Build: gcc -O3 -march=native -fopenmp -o insert64R insert64R.c ; Run: ./insert64R NF NH DEG1 DEG2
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
#define MAXH 34
static int NH=22,DEG1=6,DEG2=4,NF=2;
/* base terms base[h][m][r] (undeformed), computed once */
static u64 base[MAXH+1][MAXH+1][MAXH/2+2];
static void mkbase(void){
  u64 half=frac(1,2),q=frac(1,4),t3=frac(3,4),i9=frac(1,9);
  for(int h=1;h<=NH;h++){
    u64 e=frac(-(2*h+1),2); u64 fact=1;
    for(int m=1;m<=h;m++){
      fact=mulm(fact,fromll(m));
      u64 me=addm(fromll(m),e);
      u64 X=mulm(mulm(fromll((m&1)?-m:m),pochm(addm(half,e),m)),invm(mulm(mulm(fact,powm(3,m)),mulm(8,mulm(me,mulm(me,me))))));
      X=mulm(X,mulm(fromll(-2),powm(t3,h)));
      u64 c=mulm(addm(me,half),half);
      for(int r=0;m+2*r<=h;r++){
        u64 F=mulm(mulm(pochm(addm(c,q),r),pochm(c,r)),pochm(addm(c,half),r));
        u64 d=pochm(addm(c,t3),r); d=mulm(d,mulm(d,d));
        F=mulm(F,mulm(invm(d),mulm(subm(addm(fromll(8*r),mulm(8,c)),1),powm(i9,r))));
        base[h][m][r]=mulm(X,F);
      }
    }
  }
}
typedef struct{int a2;int mu;int L;int e;}FT;   /* a = a2/4, mu = mu/2 (quarter / half units) */
static FT ft[700]; static int nft=0;
static int Lval(int L,int h,int m,int r){switch(L){case 0:return m;case 1:return m-1;case 2:return r;case 3:return 2*r;case 4:return m+r;case 5:return m+2*r;case 6:return h-m;case 7:return h-m-2*r;case 8:return h-m-r;default:return h-r;}}
static u64 facv(const FT*f,int h,int m,int r){
  int L=Lval(f->L,h,m,r); if(L<0) return 0;
  u64 a=frac(f->a2,4), x=frac(2*h+1,2);
  u64 num=pochm(subm(a,mulm(frac(f->mu,2),x)),L), den=pochm(a,L);
  return f->e>0?mulm(num,invm(den)):(num?mulm(den,invm(num)):(u64)-1);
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
  if(argc>1)NF=atoi(argv[1]); if(argc>2)NH=atoi(argv[2]); if(argc>3)DEG1=atoi(argv[3]); if(argc>4)DEG2=atoi(argv[4]);
  mkbase();
  /* a in {1/2,1,3/2} (a4 = 2,4,6) with every length; a in {1/4,3/4,5/4,7/4} only with L = r (p-integral since r <= (p-3)/4);
     mu in {+-1/2, +-1, +-3/2, +-2} (mu2 = +-1..4) */
  int A4h[3]={2,4,6}, A4q[4]={1,3,5,7}, MU2[8]={1,-1,2,-2,3,-3,4,-4};
  for(int L=0;L<10;L++) for(int ai=0;ai<3;ai++) for(int mi=0;mi<8;mi++) for(int e=-1;e<=1;e+=2){ft[nft].a2=A4h[ai];ft[nft].mu=MU2[mi];ft[nft].L=L;ft[nft].e=e;nft++;}
  for(int ai=0;ai<4;ai++) for(int mi=0;mi<8;mi++) for(int e=-1;e<=1;e+=2){ft[nft].a2=A4q[ai];ft[nft].mu=MU2[mi];ft[nft].L=2;ft[nft].e=e;nft++;}
  long ncomb=0; int idx[3];
  /* enumerate combinations i<j<k */
  long tot= NF==1? nft : NF==2 ? (long)nft*(nft-1)/2 : (long)nft*(nft-1)*(nft-2)/6;
  fprintf(stderr,"factor types %d, combinations %ld\n",nft,tot);
  long hits=0;
  #pragma omp parallel for schedule(dynamic,16) reduction(+:hits)
  for(int i=0;i<nft;i++){
    int J0 = NF>=2 ? i+1 : nft, J1 = NF>=2 ? nft : nft+1;
    for(int j=(NF>=2?i+1:-1); j<(NF>=2?nft:0); j++){
      int K0 = NF>=3 ? j+1 : -1, K1 = NF>=3 ? nft : 0;
      for(int k=K0;k<K1;k++){
        int lst[3]; int nl=0; lst[nl++]=i; if(NF>=2) lst[nl++]=j; if(NF>=3) lst[nl++]=k;
        /* skip combos with the same (a,L) twice */
        int bad=0; for(int s=0;s<nl;s++) for(int t=s+1;t<nl;t++) if(ft[lst[s]].a2==ft[lst[t]].a2&&ft[lst[s]].L==ft[lst[t]].L) bad=1;
        if(bad) continue;
        u64 G[MAXH]; int ok=1;
        for(int h=1;h<=NH&&ok;h++){
          u64 S=0;
          for(int m=1;m<=h&&ok;m++) for(int r=0;m+2*r<=h;r++){
            u64 t=base[h][m][r];
            for(int s=0;s<nl;s++){u64 f=facv(&ft[lst[s]],h,m,r); if(f==(u64)-1){ok=0;break;} t=mulm(t,f);}
            S=addm(S,t);
          }
          G[h-1]=S;
        }
        if(!ok) continue;
        int z=1; for(int q2=0;q2<NH;q2++) if(G[q2]){z=0;break;} if(z) continue;
        int hy=hasrec(G,NH,1,DEG1), r2=hasrec(G,NH,2,DEG2);
        if(hy==1||r2==1){
          #pragma omp critical
          { printf("%s",hy==1?"HYP ":"ORD2"); for(int s=0;s<nl;s++){FT*f=&ft[lst[s]]; printf(" [a=%d/4 mu=%d/2 L=%d e=%d]",f->a2,f->mu,f->L,f->e);} printf("\n"); fflush(stdout);} hits++; }
      }
    }
  }
  fprintf(stderr,"done; hits %ld\n",hits); return 0;
}
