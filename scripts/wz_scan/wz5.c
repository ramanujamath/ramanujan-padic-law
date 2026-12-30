// Fast WZ-pair scan: F=P(n,k)H, G=Q(n,k)/D(n,k) H, F(n,k-1)-F(n,k)=G(n+1,k)-G(n,k), F(n,0)=(alpha+beta n)H(n,0).
// H = z^n x^k prod (b)_{s n + t k}^e ; x free (linearized). Arithmetic mod 2^61-1.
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
static u64 fr(long a,long b){u64 x=(u64)((a%(long)PR+(long)PR)%(long)PR), y=(u64)((b%(long)PR+(long)PR)%(long)PR);return mul(x,inv(y));}
#define NPT 36
#define MAXT 64
typedef struct {u64 b; int s,t;} FT;
FT ftypes[MAXT]; int nft=0;
u64 PN[NPT],PK[NPT];
u64 A[NPT][MAXT],C[NPT][MAXT],IA[NPT][MAXT],IC[NPT][MAXT]; int bad[NPT][MAXT];
static u64 sr(u64 b,u64 L,int d,int *z){u64 r=1; if(d>0){for(int i=0;i<d;i++) r=mul(r,add(add(b,L),(u64)i));}
  else if(d<0){u64 q=1; for(int i=1;i<=-d;i++) q=mul(q,sub(add(b,L),(u64)i)); if(!q){*z=1;return 0;} r=inv(q);} if(!r)*z=1; return r;}
int addtype(u64 b,int s,int t){for(int i=0;i<nft;i++) if(ftypes[i].b==b&&ftypes[i].s==s&&ftypes[i].t==t) return i; ftypes[nft].b=b;ftypes[nft].s=s;ftypes[nft].t=t; return nft++;}
void precompute(){for(int p=0;p<NPT;p++) for(int i=0;i<nft;i++){int z=0; u64 L=add(mul((u64)(ftypes[i].s+PR)%PR,PN[p]), mul((u64)((ftypes[i].t+(long)PR)%PR),PK[p]));
  u64 a=sr(ftypes[i].b,L,-ftypes[i].t,&z), c=sr(ftypes[i].b,L,ftypes[i].s,&z); bad[p][i]=z; A[p][i]=a;C[p][i]=c; IA[p][i]=a?inv(a):0; IC[p][i]=c?inv(c):0;}}
// monomials for Q: n^i k^j, i+j<=3
int MI[10],MJ[10]; 
#define NU 17
static u64 M[NPT][NU+1];
int solve(int nr,u64 *sol){int piv[NU],r=0; for(int c=0;c<NU;c++){int pr=-1; for(int i=r;i<nr;i++) if(M[i][c]){pr=i;break;} if(pr<0){piv[c]=-1;continue;}
  if(pr!=r) for(int j=0;j<=NU;j++){u64 t=M[r][j];M[r][j]=M[pr][j];M[pr][j]=t;}
  u64 iv=inv(M[r][c]); for(int j=0;j<=NU;j++) M[r][j]=mul(M[r][j],iv);
  for(int i=0;i<nr;i++) if(i!=r&&M[i][c]){u64 f=M[i][c]; for(int j=0;j<=NU;j++) M[i][j]=sub(M[i][j],mul(f,M[r][j]));}
  piv[c]=r; r++;}
  for(int i=r;i<nr;i++) if(M[i][NU]) return 0;
  for(int c=0;c<NU;c++) sol[c]=piv[c]>=0?M[piv[c]][NU]:0; return 1;}
// kernel: list of (type index, exponent)
int test(int nf,int *ty,int *ex,u64 z,u64 al,u64 be,long Ds,long Dt,u64 Dc,int npts,u64 *sol){
  int nr=0;
  for(int p=0;p<npts;p++){u64 n=PN[p],k=PK[p]; u64 r1=1,r2=z; int skip=0;
    for(int f=0;f<nf;f++){int i=ty[f],e=ex[f]; if(bad[p][i]){skip=1;break;}
      if(e>0){r1=mul(r1,pw(A[p][i],e)); r2=mul(r2,pw(C[p][i],e));} else {r1=mul(r1,pw(IA[p][i],-e)); r2=mul(r2,pw(IC[p][i],-e));}}
    if(skip) continue;
    u64 d0=add(add(mul((Ds%(long)PR+PR)%PR,n),mul((Dt%(long)PR+PR)%PR,k)),Dc); u64 d1=add(d0,(Ds%(long)PR+PR)%PR);
    if(!d0||!d1) continue; u64 i0=inv(d0),i1=inv(d1); u64 km=sub(k,1),n1=add(n,1);
    u64 P0=add(al,mul(be,n)); u64 *row=M[nr]; int c=0;
    row[c++]=mul(P0,r1);
    u64 pm1[3]={km, mul(km,n), mul(km,km)}; u64 pm0[3]={k,mul(k,n),mul(k,k)};
    for(int j=0;j<3;j++) row[c++]=mul(pm1[j],r1);
    for(int j=0;j<3;j++) row[c++]=sub(0,pm0[j]);
    for(int m=0;m<10;m++){u64 a=mul(pw(n,MI[m]),pw(k,MJ[m])), b=mul(pw(n1,MI[m]),pw(k,MJ[m])); row[c++]=sub(mul(a,i0),mul(mul(b,i1),r2));}
    row[c]=P0; nr++;}
  if(nr<NU+2) return 0;
  if(!solve(nr,sol)) return 0;
  if(sol[0]==0) return 0;
  for(int m=0;m<3;m++) if(sol[1+m]!=mul(sol[4+m],sol[0])) return 0;
  return 1;}

// wz5.c (2026-12-30, wave 5 task 2): wz.c with general slots (b)_{s n + t k}, s in {1,2,3,4,6}, t in [-2,2],
// several representations of the row's term, k-only factors with exponent in {-2,-1,1,2}. Terminating kernels only
// (a factor 1/(1)_{n-k}^e, e>0). F(n,0) = (alpha+beta n) H(n,0), H(n,0) = zeff^n prod (b)_{s n}^E.
// usage: ./wz5 REP zn zd alpha beta [kmaxnz] [part nparts]
//   REP 21: (1/2)^3/(1)^3            REP 31: (1/2)(1/3)(2/3)/(1)^3     REP 32: (1/2)(1)_{3n}/(1)^4, zeff = z/27
//   REP 41: (1/2)(1/4)(3/4)/(1)^3    REP 42: (1/2)(1/2)_{2n}/(1)^3, zeff = z/4
//   REP 61: (1/2)(1/6)(5/6)/(1)^3    REP 62: (1/2)_{3n}... not used
typedef struct {u64 b; int s; int E;} SL;
int main(int argc,char**argv){
  int rep=atoi(argv[1]); long zn=atol(argv[2]), zd=atol(argv[3]); u64 al=fr(atol(argv[4]),1), be=fr(atol(argv[5]),1);
  int kmaxnz=argc>6?atoi(argv[6]):2; int part=argc>7?atoi(argv[7]):0, nparts=argc>8?atoi(argv[8]):1;
  {int m=0; for(int i=0;i<=3;i++) for(int j=0;j<=3-i;j++){MI[m]=i;MJ[m]=j;m++;}}
  srand(12345); for(int p=0;p<NPT;p++){PN[p]=((u64)rand()*1000003ULL+rand())%PR; PK[p]=((u64)rand()*999983ULL+rand())%PR;}
  SL sl[4]; int ns=0; long zmul=1;
  if(rep==21){sl[0]=(SL){fr(1,2),1,3}; sl[1]=(SL){1,1,-3}; ns=2;}
  else if(rep==31){sl[0]=(SL){fr(1,2),1,1}; sl[1]=(SL){fr(1,3),1,1}; sl[2]=(SL){fr(2,3),1,1}; sl[3]=(SL){1,1,-3}; ns=4;}
  else if(rep==32){sl[0]=(SL){fr(1,2),1,1}; sl[1]=(SL){1,3,1}; sl[2]=(SL){1,1,-4}; ns=3; zmul=27;}
  else if(rep==41){sl[0]=(SL){fr(1,2),1,1}; sl[1]=(SL){fr(1,4),1,1}; sl[2]=(SL){fr(3,4),1,1}; sl[3]=(SL){1,1,-3}; ns=4;}
  else if(rep==42){sl[0]=(SL){fr(1,2),1,1}; sl[1]=(SL){fr(1,2),2,1}; sl[2]=(SL){1,1,-3}; ns=3; zmul=4;}
  else if(rep==61){sl[0]=(SL){fr(1,2),1,1}; sl[1]=(SL){fr(1,6),1,1}; sl[2]=(SL){fr(5,6),1,1}; sl[3]=(SL){1,1,-3}; ns=4;}
  else {fprintf(stderr,"bad rep\n"); return 1;}
  u64 z=fr(zn,zd*zmul);
  // per slot: list of exponent vectors over t in [-2..2]
  static int opt[4][400][5]; int nopt[4];
  for(int s=0;s<ns;s++){nopt[s]=0; int E=sl[s].E; int tmin=(sl[s].s==1?-1:-2), tmax=(sl[s].s==1?1:2);
    if(E>0){ for(int t=tmin;t<=tmax;t++){int e[5]={0,0,0,0,0}; e[t+2]=E; memcpy(opt[s][nopt[s]++],e,sizeof e);} }
    else { int e[5]; for(int a=E;a<=0;a++) for(int b=E;b<=0;b++){int c=E-a-b; if(c>0||c<E) continue;
        e[0]=0;e[1]=a;e[2]=b;e[3]=c;e[4]=0; memcpy(opt[s][nopt[s]++],e,sizeof e);} }
  }
  int tid[4][5]; for(int s=0;s<ns;s++) for(int t=0;t<5;t++) tid[s][t]=addtype(sl[s].b,sl[s].s,t-2);
  long KBn[8]={1,1,2,1,1,3,1,5},KBd[8]={2,3,3,1,4,4,6,6}; int kid[8]; for(int i=0;i<8;i++) kid[i]=addtype(fr(KBn[i],KBd[i]),0,1);
  precompute();
  static int kc_n[2000],kc_i[2000][3],kc_e[2000][3]; int nkc=0; kc_n[nkc++]=0; int EX[4]={-2,-1,1,2};
  for(int a=0;a<8;a++) for(int ea=0;ea<4;ea++){kc_n[nkc]=1;kc_i[nkc][0]=kid[a];kc_e[nkc][0]=EX[ea];nkc++;}
  if(kmaxnz>=2) for(int a=0;a<8;a++) for(int b=a+1;b<8;b++) for(int ea=0;ea<4;ea++) for(int eb=0;eb<4;eb++){kc_n[nkc]=2;kc_i[nkc][0]=kid[a];kc_e[nkc][0]=EX[ea];kc_i[nkc][1]=kid[b];kc_e[nkc][1]=EX[eb];nkc++;}
  long ncomb=1; for(int s=0;s<ns;s++) ncomb*=nopt[s];
  fprintf(stderr,"rep %d slots %d combos %ld kcombos %d\n",rep,ns,ncomb,nkc);
  long total=0,found=0;
  for(long cc=0;cc<ncomb;cc++){ if(cc%nparts!=part) continue; if(cc%20==0){fprintf(stderr,"cc %ld/%ld found %ld\n",cc,ncomb,found);}
    long x=cc; int ty[24],ex[24],nf=0,hasterm=0;
    for(int s=0;s<ns;s++){int o=x%nopt[s]; x/=nopt[s]; for(int t=0;t<5;t++){int e=opt[s][o][t]; if(!e) continue; ty[nf]=tid[s][t]; ex[nf++]=e;
        if(sl[s].b==1&&sl[s].s==1&&t==1&&e<0) hasterm=1;}}
    if(!hasterm) continue;
    for(int kc=0;kc<nkc;kc++){int nf2=nf; int ty2[28],ex2[28]; memcpy(ty2,ty,sizeof(int)*nf); memcpy(ex2,ex,sizeof(int)*nf);
      for(int q=0;q<kc_n[kc];q++){ty2[nf2]=kc_i[kc][q];ex2[nf2++]=kc_e[kc][q];}
      long Dss[30],Dts[30]; u64 Dcs[30]; int nd=0; Dss[nd]=0;Dts[nd]=0;Dcs[nd++]=1;
      for(int f=0;f<nf;f++){FT*T=&ftypes[ty[f]]; if(T->s==0) continue; Dss[nd]=T->s; Dts[nd]=T->t; Dcs[nd++]= ex[f]>0? sub(T->b,1): T->b;}
      for(int d=0;d<nd;d++){u64 sol[NU]; total++;
        if(test(nf2,ty2,ex2,z,al,be,Dss[d],Dts[d],Dcs[d],22,sol) && test(nf2,ty2,ex2,z,al,be,Dss[d],Dts[d],Dcs[d],NPT,sol)){
          found++; printf("FOUND kernel:"); for(int f=0;f<nf2;f++){FT*T=&ftypes[ty2[f]]; printf(" [b=%llu s=%d t=%d e=%d]",(unsigned long long)T->b,T->s,T->t,ex2[f]);}
          printf(" D=(%ld,%ld,%llu) u=%llu\n",Dss[d],Dts[d],(unsigned long long)Dcs[d],(unsigned long long)sol[0]); fflush(stdout);}}}}
  fprintf(stderr,"tests %ld found %ld\n",total,found); return 0;}
