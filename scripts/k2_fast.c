/*
 * k2_fast.c -- fast Tate elimination (Belabas-Gangl Prop. 3.4) for K_2 O_F, F = Q(sqrt(-D)),
 * D = 1, 2 mod 4 (O_F = Z[s], s^2 = -D).  Removes prime ideals v from S = {Nv <= CF} in
 * decreasing order of norm, down to (but not below) the norm STOP; ideals of norm <= QA
 * (the set A, which generates Cl) and ramified ideals are never removed.
 *
 * Notation: T = current set without v (U = U_T), beta = reduction mod v, U_1 = <(1+pi U) n U>.
 * Certificate used throughout: if a, b in U n O_F, a = b mod v, v || (a-b) and (a-b)v^{-1} is
 * supported on T, then a/b in 1 + pi U, so a/b in U_1.  If N(a-b) < (Nv)^2 this holds
 * automatically for a split v whose conjugate is not in T, and for an inert v: then v^2 does not
 * divide a-b, the conjugate does not divide it (else p | a-b and N(a-b) >= p^2), and (a-b)v^{-1}
 * has norm < Nv, so all its prime factors have norm < Nv and lie in T.  Otherwise the cofactor
 * is factored and checked.
 *
 * W (generators of U): -1, the A-generators (file), and for each prime 𝔭 in T outside A an
 * element x_𝔭 of 𝔭 whose cofactor (x_𝔭)𝔭^{-1} is supported on primes of smaller norm
 * (triangular, so W generates U).
 *
 * Split v whose conjugate vbar is in T ("first of the pair"), residue field F_p:
 *   C = { x/y : rational reconstruction of each class, |x|,|y| <= sqrt p };  G = small rational
 *   primes g generating F_p^*.  For c, c' = cg in C: x g y' - y x' = p t with |t| <= g+1, so
 *   (a-b)v^{-1} = vbar (t) is supported on T: T2 and T3 hold automatically (checked: g+1 small,
 *   inert primes <= g+1 have norm < p).  T1: for w in W, a short vector (x1,y1) of
 *   {x = beta(w) y mod p} for the form N(w y - x) gives w/(x1/y1) in U_1 (certificate checked),
 *   and (x1/y1)/(x0/y0) in U_1 (rational, x1 y0 - x0 y1 = p t2, t2 checked).
 * Split v whose conjugate is not in T ("second of the pair") and inert v:
 *   C = { alpha/gamma }, alpha, gamma of norm <= X (not both rational), one per class, found by
 *   filling a table over pairs; G = small rational primes (split) generating F_p^*, or for inert
 *   v small elements generating F_{q^2}^*.  T2: N(g alpha gamma' - gamma alpha') < Nv^2
 *   (automatic) or the cofactor is factored.  T1: w/(alpha/gamma) via the certificate
 *   w gamma - alpha (factored when needed), with fallbacks.
 *
 * Usage: k2_fast D CF NS STOP QA Agenfile [logevery] [START]
 *   START > 0: process only ideals of norm <= START, assuming all ideals of larger norm were removed
 *   (so that disjoint norm ranges can run in parallel; valid if the higher range keeps nothing).
 * Output: "KEEP" lines for ideals that could not be removed, progress, and the final set.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
static double tPh[8];
static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

typedef long long ll; typedef unsigned long long ull; typedef __int128 i128;

static ll D, CF, NS, STOP, QA;
static uint32_t *spf;
static signed char *kind;          /* per rational prime: 1 split, 2 inert, 3 ramified */
static ll *rootA;                  /* split: r with r^2 = -D mod l, r <= l/2; ideal A: s = r, ideal B: s = -r */
static int *idA, *idB;
typedef struct { ll p, r; ll norm; int type; int conj; } Ideal;  /* type 1 split, 2 inert, 3 ram; r = image of s */
static Ideal *I; static int nI;
static char *inS;

static ll mulmod(ll a, ll b, ll m){ if(m < 3000000000LL) return (a*b) % m; return (ll)((i128)a*b % m); }
static ll powmod(ll a, ll e, ll m){ ll r=1%m; a%=m; if(a<0)a+=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static ll sqrtmod(ll n, ll p){
  n%=p; if(n<0)n+=p; if(n==0) return 0; if(p==2) return n;
  if(p%4==3) return powmod(n,(p+1)/4,p);
  ll q=p-1; int s=0; while(!(q&1)){q>>=1;s++;}
  ll z=2; while(powmod(z,(p-1)/2,p)!=p-1) z++;
  ll M=s, c=powmod(z,q,p), t=powmod(n,q,p), R=powmod(n,(q+1)/2,p);
  while(t!=1){ ll i=0, tt=t; while(tt!=1){ tt=mulmod(tt,tt,p); i++; }
    ll b=c; for(ll j=0;j<M-i-1;j++) b=mulmod(b,b,p);
    M=i; c=mulmod(b,b,p); t=mulmod(t,c,p); R=mulmod(R,b,p); }
  return R;
}
static ll invmod(ll a, ll m){ ll g=m, x=0, x1=1, a1=((a%m)+m)%m; ll b=a1; while(b){ ll q=g/b, t=g-q*b; g=b; b=t; t=x-q*x1; x=x1; x1=t; } return ((x%m)+m)%m; }

static i128 normx(ll a, ll b){ return (i128)a*a + (i128)D*b*b; }

static int factor_small(ull m, ull *pr, int *ex){  /* m <= NS */
  int k=0; while(m>1){ ull q=spf[m]; int e=0; while(m%q==0){m/=q;e++;} pr[k]=q; ex[k]=e; k++; } return k; }

static int vl(ll x, ll l){ int v=0; if(x==0) return 99; while(x%l==0){x/=l;v++;} return v; }

/* valuations of a + b s at the ideals above the rational prime l (l | N), e = v_l(N).
   returns via out ideal indices and valuations (up to 2 entries) */
static int vals_at(ll a, ll b, ll l, int e, int *oid, int *oval){
  int kd = kind[l];
  if(kd==3){ oid[0]=idA[l]; oval[0]=e; return 1; }
  if(kd==2){ oid[0]=idA[l]; oval[0]=e/2; return 1; }
  int t = vl(a,l); int tb = vl(b,l); if(tb<t) t=tb;
  ll aa=a, bb=b; for(int j=0;j<t;j++){ aa/=l; bb/=l; }
  int vA=t, vB=t, rest=e-2*t;
  if(rest>0){ ll r=rootA[l]; ll x = ((aa % l) + mulmod(((bb%l)+l)%l, r, l)) % l; if(x<0) x+=l;
    if(x==0) vA+=rest; else vB+=rest; }
  int k=0; oid[k]=idA[l]; oval[k]=vA; k++; oid[k]=idB[l]; oval[k]=vB; k++; return k;
}

/* is the element a + b s (nonzero) a T-unit (all prime factors in inS)?  norm must be <= NS */
static int is_unit_T(ll a, ll b){
  i128 N = normx(a,b); if(N==0) return 0; if(N > (i128)NS) return -1;
  ull pr[64]; int ex[64]; int k = factor_small((ull)N, pr, ex);
  for(int i=0;i<k;i++){ ll l=(ll)pr[i]; if(l > CF) return 0; if(kind[l]==2 && idA[l]<0) return 0;
    int oid[2], ov[2]; int m = vals_at(a,b,l,ex[i],oid,ov);
    for(int j=0;j<m;j++) if(ov[j]>0 && (oid[j]<0 || !inS[oid[j]])) return 0; }
  return 1;
}
/* rational integer x != 0 a T-unit? */
static int rat_unit_T(ll x){ if(x<0) x=-x; if(x==0) return 0; if(x==1) return 1; if((ull)x > (ull)NS) return -1;
  ull pr[64]; int ex[64]; int k = factor_small((ull)x, pr, ex);
  for(int i=0;i<k;i++){ ll l=(ll)pr[i]; if(l > CF) return 0; int kd=kind[l];
    if(kd==3){ if(!inS[idA[l]]) return 0; }
    else if(kd==2){ if(idA[l]<0 || !inS[idA[l]]) return 0; }
    else { if(!inS[idA[l]] || !inS[idB[l]]) return 0; } }
  return 1;
}

/* certificate: delta = a + b s in v (assumed), check v || delta and delta v^{-1} supported on T.
   iv = index of v.  returns 1 ok, 0 fail, 2 ok automatically */
static ll nfactor_calls = 0;
static int cert_ok(ll a, ll b, int iv){
  i128 N = normx(a,b); if(N==0) return 1; /* a = b: ratio 1 */
  i128 Q = I[iv].norm;
  if(N < Q*Q) return 2;
  if(N % Q != 0) return 0;
  i128 m = N / Q; if(m > (i128)NS) return 0;
  nfactor_calls++;
  ull pr[64]; int ex[64]; int k = factor_small((ull)m, pr, ex);
  /* include the prime of v itself */
  ll pv = I[iv].p; int ev = (I[iv].type==2)?2:1; int found=0;
  for(int i=0;i<k;i++) if((ll)pr[i]==pv){ ex[i]+=ev; found=1; }
  if(!found){ pr[k]=pv; ex[k]=ev; k++; }
  for(int i=0;i<k;i++){ ll l=(ll)pr[i]; if(l > CF) return 0; if(kind[l]==2 && idA[l]<0) return 0;
    int oid[2], ov[2]; int mm = vals_at(a,b,l,ex[i],oid,ov);
    for(int j=0;j<mm;j++){ int id=oid[j], val=ov[j];
      if(id==iv){ if(val!=1) return 0; continue; }
      if(val>0 && (id<0 || !inS[id])) return 0; } }
  return 1;
}

/* rational reconstruction: x = c y mod p, |x| < sqrt p, |y| <= sqrt p */
static void ratrec(ll c, ll p, ll *x, ll *y){
  ll r0=p, r1=c, t0=0, t1=1;
  while((i128)r1*r1 > p){ ll q=r0/r1, t=r0-q*r1; r0=r1; r1=t; t=t0-q*t1; t0=t1; t1=t; }
  *x=r1; *y=t1;
}

/* W */
static int nAg; static ll *Aga, *Agb;
static ll *Xa, *Xb;   /* x_𝔭 per ideal (non-A) */

static void gauss2(ll *e1a, ll *e1b, ll *e2a, ll *e2b){
  for(int it=0; it<1000; it++){
    if(normx(*e2a,*e2b) < normx(*e1a,*e1b)){ ll t; t=*e1a;*e1a=*e2a;*e2a=t; t=*e1b;*e1b=*e2b;*e2b=t; }
    long double n1 = (long double)normx(*e1a,*e1b);
    long double ip = (long double)(*e1a)*(*e2a) + (long double)D*(*e1b)*(*e2b);
    ll mu = llroundl(ip/n1); if(mu==0) break;
    *e2a -= mu*(*e1a); *e2b -= mu*(*e1b);
  }
}

/* small elements list for tables */
static ll nEl; static int *Ea, *Eb; static ll *En;
static int cmp3(const void *x, const void *y){ const ll *u=x,*w=y; return (u[0]>w[0])-(u[0]<w[0]); }

/* ---------- residue arithmetic for the current ideal ---------- */
static ll Rp, Rr; static int Rinert; static ll NC;   /* NC = number of classes incl. 0 */
static ll res_of(ll a, ll b){
  if(!Rinert){ ll x = (a % Rp + mulmod(((b%Rp)+Rp)%Rp, Rr, Rp)) % Rp; if(x<0) x+=Rp; return x; }
  ll x=a%Rp, y=b%Rp; if(x<0)x+=Rp; if(y<0)y+=Rp; return x*Rp+y;
}
static ll rmul(ll x, ll y){
  if(!Rinert) return mulmod(x,y,Rp);
  ll a=x/Rp,b=x%Rp,c=y/Rp,e=y%Rp; ll Dm=D%Rp;
  ll re=(mulmod(a,c,Rp) - mulmod(Dm,mulmod(b,e,Rp),Rp) + Rp)%Rp; ll im=(mulmod(a,e,Rp)+mulmod(b,c,Rp))%Rp;
  return re*Rp+im;
}
static ll rinv(ll x){
  if(!Rinert) return invmod(x,Rp);
  ll a=x/Rp,b=x%Rp; ll n=(mulmod(a,a,Rp)+mulmod(D%Rp,mulmod(b,b,Rp),Rp))%Rp; ll ni=invmod(n,Rp);
  return mulmod(a,ni,Rp)*Rp + (Rp - mulmod(b,ni,Rp))%Rp;
}
static ll rone(void){ return Rinert? Rp : 1; }
static ll rpow(ll x, ll e){ ll r=rone(); while(e){ if(e&1) r=rmul(r,x); x=rmul(x,x); e>>=1; } return r; }

/* does the set of residues gens generate the cyclic group of order ordk? */
static int generates(ll *gres, int ng, ll ordk){
  ull pf[64]; int pe[64]; int nk = factor_small((ull)ordk, pf, pe);
  for(int k=0;k<nk;k++){ int ok=0; for(int i=0;i<ng && !ok;i++){ if(rpow(gres[i], ordk/(ll)pf[k]) != rone()) ok=1; } if(!ok) return 0; }
  return 1;
}


/* ---- hard-prime table globals (for T2 links and repair) ---- */
static int *tabA, *tabG, *amap; static ll *ares_g; static ll nA_g; static int ivg; static ll gres_g[32], ga_g[32], gb_g[32]; static int ng_g;
static ll statT2rep = 0;
static int link_rep(ll c, ll c2, int k){   /* (rep c) * g_k / (rep c2) in U_1 ? */
  ll al_a=Ea[tabA[c]], al_b=Eb[tabA[c]], gm_a=Ea[tabG[c]], gm_b=Eb[tabG[c]];
  ll al2_a=Ea[tabA[c2]], al2_b=Eb[tabA[c2]], gm2_a=Ea[tabG[c2]], gm2_b=Eb[tabG[c2]];
  ll t1a = al_a*gm2_a - D*al_b*gm2_b, t1b = al_a*gm2_b + al_b*gm2_a;
  ll aa_ = ga_g[k]*t1a - D*gb_g[k]*t1b, ab_ = ga_g[k]*t1b + gb_g[k]*t1a;
  ll ba_ = gm_a*al2_a - D*gm_b*al2_b, bb_ = gm_a*al2_b + gm_b*al2_a;
  return cert_ok(aa_-ba_, ab_-bb_, ivg);
}
static int link_ok(ll c, int k){ return link_rep(c, rmul(c, gres_g[k]), k); }
static int class_links_ok(ll c){
  for(int k=0;k<ng_g;k++){ if(!link_rep(c, rmul(c,gres_g[k]), k)) return 0;
    ll cp = rmul(c, rinv(gres_g[k])); if(!link_rep(cp, c, k)) return 0; }
  return 1;
}
static int cmpd2(const void *x, const void *y){ const double *u=x,*w=y; return (u[0]>w[0])-(u[0]<w[0]); }
static int repair(ll c){
  int oa=tabA[c], og=tabG[c];
  static double *cand=NULL; if(!cand) cand=malloc(sizeof(double)*3*4096);
  int nc=0;
  for(ll j=0;j<nA_g && nc<4096;j++){ if(!ares_g[j]) continue;
    int ia = amap[rmul(c, ares_g[j])]; if(ia<0) continue; if(!Rinert && Eb[ia]==0 && Eb[j]==0) continue;
    double sc = En[ia]>En[j] ? (double)En[ia] : (double)En[j];
    cand[3*nc]=sc; cand[3*nc+1]=ia; cand[3*nc+2]=(double)j; nc++; }
  qsort(cand, nc, 3*sizeof(double), cmpd2);
  for(int k=0;k<nc && k<600;k++){ tabA[c]=(int)cand[3*k+1]; tabG[c]=(int)cand[3*k+2];
    if(class_links_ok(c)) return 1; }
  tabA[c]=oa; tabG[c]=og; return 0;
}

/* greedy generating set of F_p^* (split v) among -1 and small rational primes: an element is
   added only if it is a non-l-th power for some prime l | p-1 not yet covered */
static int greedy_rational_G(ll *gres, ll *ga, ll *gb, ll ordk, int needsmallinert){
  ull pf[64]; int pe[64]; int nk = factor_small((ull)ordk, pf, pe); int sat[64]; for(int k=0;k<nk;k++) sat[k]=0;
  int ng=0;
  for(ll g=-1; g<2000 && ng<16; g++){
    if(g==0 || g==1) continue;
    if(g>1){ if(spf[g]!=g || g==Rp) continue; if(kind[g]==2 && g*g>=Rp) continue; if(needsmallinert && (g+1)*(g+1)>=Rp) continue; }
    ll r = ((g%Rp)+Rp)%Rp; int gain=0;
    for(int k=0;k<nk;k++) if(!sat[k] && rpow(r, ordk/(ll)pf[k]) != rone()) gain=1;
    if(!gain) continue;
    for(int k=0;k<nk;k++) if(rpow(r, ordk/(ll)pf[k]) != rone()) sat[k]=1;
    gres[ng]=r; ga[ng]=g; gb[ng]=0; ng++;
    int all=1; for(int k=0;k<nk;k++) if(!sat[k]) all=0; if(all) return ng; }
  return -ng;
}

/* ---------------- inert v = (q): structured representatives ----------------
   C = { rr(rho) * eta_t }: rho in F_q^* (rational reconstruction rr, |x|,|y| <= sqrt q), eta_t a short
   element of O_F in the coset t in P^1(F_q) of F_q^* in F_{q^2}^* (eta_oo = 1).
   T2 for rational g: ratio rr(rho) g / rr(rho g) is rational with numerator minus denominator = q t,
   |t| <= |g|+1 < q: automatic.  T2 for one non-rational h: eta_t h = sigma_t eta_t' (mod q); for
   c = rho eta_t the ratio factors as [eta_t h / (rr(sigma_t) eta_t')] * [rr(rho) rr(sigma_t) / rr(rho sigma_t)];
   the second factor is rational with difference q t'', |t''| <= 2 sqrt q < q: automatic; the first
   is certified once per t (q+1 certificates).  T1 per w as usual. */
static ll *etaA, *etaB; static ll etacap = 0;
static ll eta_of_t(ll t, ll q, ll *ea, ll *eb){    /* shortest (a,b), a = t b mod q, under a^2 + D b^2 */
  ll ux=q, uy=0, vx=t, vy=1;
  for(int it=0; it<300; it++){
    long double fu=(long double)ux*ux+(long double)D*uy*uy, fv=(long double)vx*vx+(long double)D*vy*vy;
    if(fv<fu){ ll tt; tt=ux; ux=vx; vx=tt; tt=uy; uy=vy; vy=tt; long double tf=fu; fu=fv; fv=tf; }
    long double ip=(long double)ux*vx+(long double)D*uy*vy; ll mu=llroundl(ip/fu); if(mu==0) break; vx-=mu*ux; vy-=mu*uy; }
  *ea=ux; *eb=uy; return 0;
}
/* coset index t (0..q-1 finite, q = infinity) and rho with element = rho * eta_t (mod q) */
static void decomp(ll x0, ll x1, ll q, ll *t, ll *rho){
  x0%=q; if(x0<0) x0+=q; x1%=q; if(x1<0) x1+=q;
  if(x1==0){ *t=q; *rho=x0; return; }
  ll tt = mulmod(x0, invmod(x1,q), q); *t=tt;
  ll eb = ((etaB[tt]%q)+q)%q;        /* eta_t = b_t (t + s) mod q, so element/eta_t = x1/b_t */
  *rho = mulmod(x1, invmod(eb,q), q);
}
static int rat_link_ok(ll x1, ll y1, ll x2, ll y2, ll q){   /* (x1/y1)/(x2/y2) in U_1 for v=(q) */
  i128 dd = (i128)x1*y2 - (i128)x2*y1; if(dd==0) return 1; if(dd % q) return 0;
  ll t = (ll)(dd/q); if(t % q == 0) return 0; return rat_unit_T(t)==1;
}
static int inert_test(int iv, const char **why){
  ll q = I[iv].p; ll q2 = q*q;
  if(q+1 > etacap){ etacap=q+1; etaA=realloc(etaA,sizeof(ll)*etacap); etaB=realloc(etaB,sizeof(ll)*etacap); }
  for(ll t=0;t<q;t++){ eta_of_t(t,q,&etaA[t],&etaB[t]); if(normx(etaA[t],etaB[t]) >= (i128)q2){ *why="eta too big"; return 0; } }
  etaA[q]=1; etaB[q]=0;
  /* rational G for F_q^* (greedy), checked in F_q */
  Rp=q; Rinert=0; Rr=0;
  ll gres[32], ga[32], gb[32]; int ng = greedy_rational_G(gres, ga, gb, q-1, 1);
  Rinert=1;
  if(ng<=0){ *why="no rational G"; return 0; }
  /* h: small non-rational elements whose image generates F_{q^2}^* modulo F_q^*; take the first one
     for which all q+1 coset certificates pass */
  ull pf[64]; int pe[64]; int nk = factor_small((ull)(q+1), pf, pe);
  int hgood=0, ntried=0;
  for(ll ih=0; ih<nEl && !hgood && ntried<60; ih++){
    if(Eb[ih]==0) continue; if(En[ih] >= q2) break;
    ll r0 = res_of(Ea[ih],Eb[ih]); if(r0==0) continue; ll z = rpow(r0, q-1); int okg=1;
    for(int k=0;k<nk;k++) if(rpow(z,(q+1)/(ll)pf[k])==rone()){ okg=0; break; }
    if(!okg || is_unit_T(Ea[ih],Eb[ih])!=1) continue;
    ntried++;
    ll hA=Ea[ih], hB=Eb[ih]; int allok=1;
    for(ll t=0;t<=q && allok;t++){
      ll ea=etaA[t], eb=etaB[t];
      ll pa = ea*hA - D*eb*hB, pb = ea*hB + eb*hA;
      ll t2, sig; decomp(pa, pb, q, &t2, &sig);
      ll xs, ys; ratrec(sig, q, &xs, &ys);
      ll da = pa*ys - xs*etaA[t2], db = pb*ys - xs*etaB[t2];
      if(cert_ok(da,db,iv)) continue;
      /* fallback: rational multiples / other short elements eta' of coset t2 */
      int ok=0;
      ll ux=q, uy=0, vx=(t2<q? t2:1), vy=(t2<q?1:0);
      if(t2<q){ for(int it=0; it<300; it++){
        long double fu=(long double)ux*ux+(long double)D*uy*uy, fv=(long double)vx*vx+(long double)D*vy*vy;
        if(fv<fu){ ll tt; tt=ux; ux=vx; vx=tt; tt=uy; uy=vy; vy=tt; long double tf=fu; fu=fv; fv=tf; }
        long double ip=(long double)ux*vx+(long double)D*uy*vy; ll mu=llroundl(ip/fu); if(mu==0) break; vx-=mu*ux; vy-=mu*uy; } }
      for(int s2=1; s2<=6 && !ok; s2++) for(int i=-s2;i<=s2 && !ok;i++) for(int j=-s2;j<=s2 && !ok;j++){
        if((i<0?-i:i)!=s2 && (j<0?-j:j)!=s2) continue;
        ll ea2, eb2;
        if(t2<q){ ea2 = i*ux + j*vx; eb2 = i*uy + j*vy; if(eb2==0) continue; }
        else { if(j!=0) continue; ea2 = i; eb2 = 0; if(i<=1 && i>=-1) continue; }
        if(normx(ea2,eb2) >= (i128)q2) continue;
        ll t4, lam; decomp(ea2, eb2, q, &t4, &lam); if(t4!=t2 || lam==0) continue;
        ll sl = mulmod(sig, invmod(lam,q), q); ll x5,y5; ratrec(sl,q,&x5,&y5);
        if(rat_unit_T(x5)!=1 || rat_unit_T(y5)!=1) continue;
        ll d1a = pa*y5 - x5*ea2, d1b = pb*y5 - x5*eb2;
        if(!cert_ok(d1a,d1b,iv)) continue;
        ll xl, yl; ratrec(lam,q,&xl,&yl);
        if(rat_unit_T(xl)!=1 || rat_unit_T(yl)!=1) continue;
        ll d2a = ea2*yl - xl*etaA[t2], d2b = eb2*yl - xl*etaB[t2];
        if(!cert_ok(d2a,d2b,iv)) continue;
        i128 num = (i128)x5*xl*ys, den = (i128)y5*yl*xs;
        i128 dd = num - den; if(dd!=0){ if(dd % q) continue; i128 tq = dd/q; if(tq % q == 0) continue; if(tq > (i128)NS || -tq > (i128)NS) continue; if(rat_unit_T((ll)tq)!=1) continue; }
        ok=1; }
      if(!ok) allok=0;
    }
    if(allok) hgood=1;
  }
  if(!hgood){ *why="T2 h"; return 0; }
  /* T1 */
  for(int k=-1; k<nAg+nI; k++){
    ll wa, wb;
    if(k==-1){ wa=-1; wb=0; }
    else if(k<nAg){ wa=Aga[k]; wb=Agb[k]; }
    else { int j=k-nAg; if(!inS[j] || I[j].norm<=QA || I[j].type==3) continue; wa=Xa[j]; wb=Xb[j]; }
    ll t, rho; decomp(wa, wb, q, &t, &rho); if(rho==0){ *why="W in v"; return 0; }
    ll x0,y0; ratrec(rho,q,&x0,&y0);
    ll da = wa*y0 - x0*etaA[t], db = wb*y0 - x0*etaB[t];
    if(cert_ok(da,db,iv)) continue;
    /* fallback: other rational reps x1/y1 of rho (Euclidean-reduced lattice), linked rationally */
    int ok=0; ll ux=q, uy=0, vx=rho, vy=1;
    for(int it=0; it<200; it++){ i128 fu=(i128)ux*ux+(i128)uy*uy, fv=(i128)vx*vx+(i128)vy*vy;
      if(fv<fu){ ll tt; tt=ux; ux=vx; vx=tt; tt=uy; uy=vy; vy=tt; i128 tf=fu; fu=fv; fv=tf; }
      long double ip=(long double)ux*vx+(long double)uy*vy; ll mu=llroundl(ip/(long double)fu); if(mu==0) break; vx-=mu*ux; vy-=mu*uy; }
    for(int s2=1; s2<=6 && !ok; s2++) for(int i=-s2;i<=s2 && !ok;i++) for(int j=-s2;j<=s2 && !ok;j++){
      if((i<0?-i:i)!=s2 && (j<0?-j:j)!=s2) continue;
      ll x1=i*ux+j*vx, y1=i*uy+j*vy; if(x1==0||y1==0) continue;
      if(rat_unit_T(x1)!=1 || rat_unit_T(y1)!=1) continue;
      ll d1a = wa*y1 - x1*etaA[t], d1b = wb*y1 - x1*etaB[t];
      if(!cert_ok(d1a,d1b,iv)) continue;
      if(!rat_link_ok(x1,y1,x0,y0,q)) continue;
      ok=1; }
    if(!ok){ *why="T1 inert"; return 0; }
  }
  return 1;
}

static int *ratpos = NULL; static ll ratmax = 0;
static int ratidx(ll a){ if(a==0) return -1; ll aa = a<0? -a : a; if(aa>ratmax) return -1; return ratpos[a<0 ? ratmax+aa : aa]; }
static ll statRatRep = 0;

int main(int argc, char **argv){
  if(argc < 7){ fprintf(stderr,"usage: k2_fast D CF NS STOP QA Agenfile\n"); return 1; }
  D=atoll(argv[1]); CF=atoll(argv[2]); NS=atoll(argv[3]); STOP=atoll(argv[4]); QA=atoll(argv[5]);
  ll logevery = argc>7 ? atoll(argv[7]) : 2000;
  ll START = argc>8 ? atoll(argv[8]) : 0;   /* if > 0: assume every ideal of norm > START was already removed */
  { FILE *f=fopen(argv[6],"r"); if(!f){perror("Agen"); return 1;} ll a,b; nAg=0; Aga=malloc(sizeof(ll)*100000); Agb=malloc(sizeof(ll)*100000);
    while(fscanf(f,"%lld %lld",&a,&b)==2){ Aga[nAg]=a; Agb[nAg]=b; nAg++; } fclose(f); }
  if(NS < CF+10) NS = CF+10;
  spf = malloc(sizeof(uint32_t)*(NS+1)); if(!spf){ fprintf(stderr,"oom\n"); return 1; }
  for(ll i=0;i<=NS;i++) spf[i]=0;
  for(ll i=2;i<=NS;i++) if(!spf[i]){ spf[i]=(uint32_t)i; if(i*i<=NS) for(ll j=i*i;j<=NS;j+=i) if(!spf[j]) spf[j]=(uint32_t)i; }
  kind=calloc(CF+1,1); rootA=calloc(CF+1,sizeof(ll)); idA=malloc(sizeof(int)*(CF+1)); idB=malloc(sizeof(int)*(CF+1));
  for(ll i=0;i<=CF;i++){ idA[i]=-1; idB[i]=-1; }
  I=malloc(sizeof(Ideal)*(CF+100)); nI=0;
  for(ll p=2;p<=CF;p++){ if(spf[p]!=p) continue;
    ll md=((-D)%p+p)%p;
    if(p==2 || md==0) kind[p]=3; else if(powmod(md,(p-1)/2,p)==1) kind[p]=1; else kind[p]=2;
    if(kind[p]==3){ ll r = (p==2)? 1 : 0; I[nI]=(Ideal){p,r,p,3,-1}; idA[p]=nI; nI++; }
    else if(kind[p]==2){ if(p*p<=CF){ I[nI]=(Ideal){p,0,p*p,2,-1}; idA[p]=nI; nI++; } }
    else { ll r=sqrtmod(md,p); if(r>p-r) r=p-r; rootA[p]=r;
      I[nI]=(Ideal){p,r,p,1,nI+1}; idA[p]=nI; nI++; I[nI]=(Ideal){p,(p-r)%p,p,1,nI-1}; idB[p]=nI; nI++; }
  }
  inS=malloc(nI); for(int i=0;i<nI;i++) inS[i]=1;
  if(START>0) for(int i=0;i<nI;i++) if(I[i].norm > START && I[i].type!=3 && I[i].norm>QA) inS[i]=0;
  fprintf(stderr,"D=%lld CF=%lld ideals=%d NS=%lld\n",D,CF,nI,NS);
  /* x_𝔭: element of 𝔭 with cofactor supported on primes of norm < N𝔭 (checked), shortest first */
  Xa=malloc(sizeof(ll)*nI); Xb=malloc(sizeof(ll)*nI);
  for(int i=0;i<nI;i++){ Xa[i]=Xb[i]=0;
    if(I[i].norm<=QA || I[i].type==3) continue;
    ll e1a,e1b,e2a,e2b;
    if(I[i].type==2){ Xa[i]=I[i].p; Xb[i]=0; continue; }   /* inert: (q), cofactor trivial */
    e1a=I[i].p; e1b=0; e2a=-I[i].r; e2b=1; gauss2(&e1a,&e1b,&e2a,&e2b);
    ll bestn=-1, ba=0, bb=0;
    for(ll ii=-6; ii<=6; ii++) for(ll jj=-6; jj<=6; jj++){ if(ii==0&&jj==0) continue;
      ll xa=ii*e1a+jj*e2a, xb=ii*e1b+jj*e2b; i128 nn=normx(xa,xb);
      if(bestn>=0 && nn>=(i128)bestn) continue;
      i128 m = nn / I[i].norm; if(m > (i128)NS) continue;
      /* cofactor primes must have norm < N𝔭, and 𝔭 itself valuation exactly 1 */
      ull pr[64]; int ex[64]; int k=factor_small((ull)nn > (ull)NS ? 1 : (ull)nn, pr, ex);
      if(nn > (i128)NS){ /* factor m and add p */ k=factor_small((ull)m,pr,ex); int f=0; for(int j=0;j<k;j++) if((ll)pr[j]==I[i].p){ex[j]++; f=1;} if(!f){pr[k]=I[i].p; ex[k]=1; k++;} }
      int ok=1;
      for(int j=0;j<k && ok;j++){ ll l=(ll)pr[j]; if(l>CF){ok=0;break;} if(kind[l]==2 && idA[l]<0){ok=0;break;}
        int oid[2], ov[2]; int mm=vals_at(xa,xb,l,ex[j],oid,ov);
        for(int t=0;t<mm;t++){ if(ov[t]==0) continue; if(oid[t]==i){ if(ov[t]!=1) ok=0; continue; }
          if(oid[t]<0 || I[oid[t]].norm >= I[i].norm) ok=0; } }
      if(ok){ bestn=(ll)nn; ba=xa; bb=xb; }
    }
    if(bestn<0){ fprintf(stderr,"no triangular generator for ideal %d (p=%lld)\n",i,I[i].p); return 2; }
    Xa[i]=ba; Xb[i]=bb;
  }
  fprintf(stderr,"generators x_p done\n");
  /* small elements, sorted by norm, up to EMAX */
  ll EMAX = 6000000;
  { ll cap=0; ll BB=(ll)sqrt((double)EMAX/D)+1; for(ll b=-BB;b<=BB;b++){ ll rem=EMAX-D*b*b; if(rem<0) continue; cap += 2*(ll)sqrt((double)rem)+3; }
    ll *tmp=malloc(sizeof(ll)*3*cap); ll n=0;
    for(ll b=-BB;b<=BB;b++){ ll rem=EMAX-D*b*b; if(rem<0) continue; ll A=(ll)sqrt((double)rem);
      for(ll a=-A;a<=A;a++){ if(a==0&&b==0) continue; ll nn=a*a+D*b*b; if(nn>EMAX) continue; tmp[3*n]=nn; tmp[3*n+1]=a; tmp[3*n+2]=b; n++; } }
    qsort(tmp,n,3*sizeof(ll),cmp3); nEl=n; Ea=malloc(sizeof(int)*n); Eb=malloc(sizeof(int)*n); En=malloc(sizeof(ll)*n);
    for(ll i=0;i<n;i++){ En[i]=tmp[3*i]; Ea[i]=(int)tmp[3*i+1]; Eb[i]=(int)tmp[3*i+2]; } free(tmp);
    fprintf(stderr,"small elements: %lld up to norm %lld\n", nEl, EMAX);
    ratmax = (ll)sqrt((double)EMAX)+2; ratpos = malloc(sizeof(int)*(2*ratmax+2)); for(ll i=0;i<2*ratmax+2;i++) ratpos[i]=-1;
    for(ll i=0;i<nEl;i++) if(Eb[i]==0){ ll a=Ea[i]; ll aa=a<0?-a:a; if(aa<=ratmax) ratpos[a<0? ratmax+aa : aa]=(int)i; } }
  /* order: decreasing norm; split pairs: A (index i) then B (index i+1) */
  int *ord=malloc(sizeof(int)*nI); for(int i=0;i<nI;i++) ord[i]=i;
  /* ideals were created in increasing p; for equal p, A before B.  Process from the end, but A first. */
  int nord=0; int *pord=malloc(sizeof(int)*nI);
  for(int i=nI-1;i>=0;i--){ if(I[i].type==1 && i>0 && I[i-1].p==I[i].p){ pord[nord++]=i-1; pord[nord++]=i; i--; } else pord[nord++]=i; }
  /* inert ideals have norm p^2: merge by norm (stable sort by decreasing norm) */
  { for(int i=1;i<nord;i++){ int x=pord[i], j=i-1; while(j>=0 && I[pord[j]].norm < I[x].norm){ pord[j+1]=pord[j]; j--; } pord[j+1]=x; } }
  ll cap=0;
  int nfail=0; ll nrem=0;
  ll statAutoT1=0, statFacT1=0, statFbT1=0, statT2fac=0;
  for(int oi=0; oi<nord; oi++){
    int iv = pord[oi]; Ideal v = I[iv];
    if(v.norm < STOP) break;
    if(v.type==3 || v.norm<=QA) continue;
    if(START>0 && v.norm > START) continue;
    if(v.type!=2 && getenv("ONLYINERT")){ inS[iv]=0; continue; }
    if(v.type==2 && getenv("SKIPINERT")){   /* certified separately (k2_tate.c with CF = q^2): treat as removed */
      inS[iv]=0; printf("INERT-DEFERRED q=%lld N=%lld\n", v.p, v.norm); fflush(stdout); continue; }
    Rp=v.p; Rr=v.r; Rinert=(v.type==2); NC = Rinert? Rp*Rp : Rp;
    ll ordk = NC-1;
    int first = (v.type==1 && inS[v.conj]);
    int fail=0; const char *why="";
    inS[iv]=0;   /* T = S \ {v} */
    double t0=nowt();
    if(v.type==2 && !getenv("OLDINERT")){
      fail = !inert_test(iv, &why);
    } else if(first){
      /* G: greedy among -1 and small rational primes (T2 then automatic: |t| <= |g|+1) */
      ll gres[32]; ll gl[32], gbz[32]; int ng = greedy_rational_G(gres, gl, gbz, ordk, 1);
      if(ng<=0){ fail=1; why="no G"; }
      /* T1 */
      for(int k=-1; k<nAg+nI && !fail; k++){
        ll wa, wb;
        if(k==-1){ wa=-1; wb=0; }
        else if(k<nAg){ wa=Aga[k]; wb=Agb[k]; }
        else { int j=k-nAg; if(!inS[j] || I[j].norm<=QA || I[j].type==3) continue; wa=Xa[j]; wb=Xb[j]; }
        ll c = res_of(wa,wb); if(c==0){ fail=1; why="W in v"; break; }
        ll x0,y0; ratrec(c,Rp,&x0,&y0);
        if(wb==0){ /* rational w: w y0 - x0 = p t */
          i128 dd = (i128)wa*y0 - x0; if(dd % Rp){ fail=1; why="bug rat"; break; }
          ll t = (ll)(dd / Rp); if(t==0) continue;
          if(t % Rp == 0 || rat_unit_T(t)!=1){ fail=1; why="T1 rational w"; break; }
          statAutoT1++; continue; }
        /* candidates (x,y) with x = c y mod p: small combinations of a basis of {x = c y mod p}
           reduced for F(x,y) = N(w y - x) (certificate automatic, x may be large), then of a
           Euclidean-reduced basis (|x|,|y| ~ sqrt p, certificate factored) */
        int done=0;
        for(int pass=0; pass<2 && !done; pass++){
          ll ux=Rp, uy=0, vx=c, vy=1;
          long double K = pass==0 ? (long double)D*wb*wb : 1.0L, W0 = pass==0 ? (long double)wa : 0.0L;
          for(int it=0; it<300; it++){
            long double fu = (W0*uy - ux)*(W0*uy - ux) + K*uy*(long double)uy;
            long double fv = (W0*vy - vx)*(W0*vy - vx) + K*vy*(long double)vy;
            if(fv < fu){ ll t; t=ux; ux=vx; vx=t; t=uy; uy=vy; vy=t; long double tf=fu; fu=fv; fv=tf; }
            long double ip = (W0*uy - ux)*(W0*vy - vx) + K*uy*(long double)vy;
            ll mu = llroundl(ip/fu); if(mu==0) break; vx -= mu*ux; vy -= mu*uy; }
          for(int s2=1; s2<=8 && !done; s2++) for(int i=-s2; i<=s2 && !done; i++) for(int j=-s2; j<=s2 && !done; j++){
            if((i<0?-i:i) != s2 && (j<0?-j:j) != s2) continue;
            if(j<0 || (j==0 && i<=0)) continue;
            ll x1 = i*ux + j*vx, y1 = i*uy + j*vy;
            if(y1==0 || x1==0) continue;
            if(y1<0){ x1=-x1; y1=-y1; }
            if(rat_unit_T(x1)!=1 || rat_unit_T(y1)!=1) continue;
            ll da = wa*y1 - x1, db = wb*y1;
            int r1 = cert_ok(da,db,iv); if(!r1) continue;
            i128 dd = (i128)x1*y0 - (i128)x0*y1; if(dd % Rp) continue;
            ll t2 = (ll)(dd / Rp);
            if(t2!=0 && (t2 % Rp == 0 || rat_unit_T(t2)!=1)) continue;
            done=1; if(r1==2) statAutoT1++; else statFacT1++;
          }
        }
        if(!done){ fail=1; why="T1";
          if(getenv("K2DEBUG")){ ll x1=x0,y1=y0; if(y1<0){x1=-x1;y1=-y1;} ll da=wa*y1-x1, db=wb*y1; i128 dd=(i128)x1*y0-(i128)x0*y1;
            fprintf(stderr,"T1 fail p=%lld w=(%lld,%lld) c=%lld x0/y0=%lld/%lld short=(%lld,%lld) second=(%lld,%lld) cert=%d ux=%d uy=%d t2=%lld (rem %lld)\n",
              Rp,wa,wb,c,x0,y0,0LL,0LL,0LL,0LL,cert_ok(da,db,iv),rat_unit_T(x1),rat_unit_T(y1),(ll)(dd/Rp),(ll)(dd%Rp)); } }
      }
    } else {
      double th0=nowt();
      /* hard: table of alpha/gamma reps */
      if(NC > cap){ cap=NC; tabA=realloc(tabA,sizeof(int)*cap); tabG=realloc(tabG,sizeof(int)*cap); amap=realloc(amap,sizeof(int)*cap); }
      for(ll t=0;t<NC;t++){ tabA[t]=-1; amap[t]=-1; }
      /* A = all small elements of norm < Nv (automatically T-units), sorted by norm */
      ll nAll = 0; while(nAll<nEl && En[nAll] < v.norm) nAll++;
      /* for small Nv also admit larger elements (up to XBIG*Nv), checked to be T-units; elements that
         are not T-units get residue 0 and are never used */
      ll XB = v.norm; { ll want = (ll)(4.0*sqrt((double)NC*log((double)NC)))+200; if(nAll < want){ XB = v.norm*60; if(XB>EMAX) XB=EMAX; } }
      ll nA = nAll; while(nA<nEl && En[nA] < XB) nA++;
      ll *ares = malloc(sizeof(ll)*(nA+1)), *ainv = malloc(sizeof(ll)*(nA+1));
      for(ll i=0;i<nA;i++){ ares[i]=res_of(Ea[i],Eb[i]);
        if(i>=nAll && ares[i] && is_unit_T(Ea[i],Eb[i])!=1) ares[i]=0;
        ainv[i]= ares[i] ? rinv(ares[i]) : 0; if(ares[i] && amap[ares[i]]<0) amap[ares[i]]=(int)i; }
      /* phase 1: pairs of the smallest elements until 99% of the classes are covered */
      ll left = NC-1;
      static uint64_t *bits=NULL; static ll bitcap=0;
      ll nw = NC/64+1; if(nw>bitcap){ bitcap=nw; bits=realloc(bits,sizeof(uint64_t)*nw); }
      memset(bits,0,sizeof(uint64_t)*nw);
      ll target = (NC-1)/1000;
      double invp = 1.0/(double)Rp;
      ll side = (ll)(sqrt((double)NC*log((double)NC)*2.0))+50; if(side>nA) side=nA;
      for(ll j=0;j<side && left>target;j++){ if(!ainv[j]) continue; ll gj=ainv[j]; int rj = (Eb[j]==0) && !Rinert;
        for(ll i=0;i<side;i++){ ll ri=ares[i]; if(!ri) continue; if(rj && Eb[i]==0) continue;
          ll c;
          if(!Rinert){ ll x = ri*gj; ll q = (ll)((double)x*invp); c = x - q*Rp; if(c<0) c+=Rp; else if(c>=Rp) c-=Rp; }
          else c = rmul(ri,gj);
          if(!(bits[c>>6]>>(c&63)&1)){ bits[c>>6] |= 1ULL<<(c&63); tabA[c]=(int)i; tabG[c]=(int)j; left--; } } }
      /* phase 2: remaining classes one by one, through the residue map */
      for(ll c=1;c<NC && !fail;c++){ if(Rinert==0 && c==0) continue; if(tabA[c]>=0) continue;
        if(Rinert && c==0) continue;
        int hits=0; double best=1e300; int bi=-1, bj=-1;
        for(ll j=0;j<nA && hits<48;j++){ if(!ares[j]) continue; int ia = amap[rmul(c, ares[j])]; if(ia<0) continue;
          if(!Rinert && Eb[ia]==0 && Eb[j]==0) continue; hits++; double sc = (double)En[ia]*(double)En[j]; if(En[ia]>En[j]) sc = (double)En[ia]*En[ia]; else sc=(double)En[j]*En[j];
          if(sc<best){ best=sc; bi=ia; bj=(int)j; } }
        if(bi<0 && !Rinert){
          /* no non-rational representative: use the rational reconstruction x/y (both small rational
             elements); links between two such classes have difference 0, mixed links are repaired */
          ll xr, yr; ratrec(c, Rp, &xr, &yr); if(yr<0){ xr=-xr; yr=-yr; }
          int ixr = ratidx(xr), iyr = ratidx(yr);
          if(ixr>=0 && iyr>=0 && En[ixr] < v.norm && En[iyr] < v.norm){ bi=ixr; bj=iyr; statRatRep++; }
        }
        if(bi<0){ fail=1; why="table incomplete"; if(getenv("K2DEBUG")){ ll nh=0, nrr=0, nz=0; for(ll j=0;j<nA;j++){ if(!ares[j]){nz++; continue;} int ia=amap[rmul(c,ares[j])]; if(ia<0) continue; nh++; if(Eb[ia]==0&&Eb[j]==0) nrr++; }
          ll cntA=0; for(ll t=0;t<NC;t++) if(amap[t]>=0) cntA++;
          fprintf(stderr,"missing class c=%lld (inert=%d) nA=%lld left=%lld hits=%lld bothrational=%lld zero=%lld amapcount=%lld\n", c, Rinert, nA, left, nh, nrr, nz, cntA); } } else { tabA[c]=bi; tabG[c]=bj; left--; } }
      tPh[1]+=nowt()-th0; th0=nowt();
      /* G */
      ll gres[32]; ll ga[32], gb[32]; int ng=0;
      if(!fail){
        if(!Rinert){ ng = greedy_rational_G(gres, ga, gb, ordk, 0); if(ng<0) ng = -ng; }
        else { ull pf[64]; int pe[64]; int nk = factor_small((ull)ordk, pf, pe); int sat[64]; for(int k=0;k<nk;k++) sat[k]=0;
          for(ll i=0;i<nA && ng<32;i++){ if(!ares[i]) continue; int gain=0;
            for(int k=0;k<nk;k++) if(!sat[k] && rpow(ares[i], ordk/(ll)pf[k]) != rone()){ gain=1; }
            if(!gain) continue; if(is_unit_T(Ea[i],Eb[i])!=1) continue;
            for(int k=0;k<nk;k++) if(rpow(ares[i], ordk/(ll)pf[k]) != rone()) sat[k]=1;
            gres[ng]=ares[i]; ga[ng]=Ea[i]; gb[ng]=Eb[i]; ng++;
            int all=1; for(int k=0;k<nk;k++) if(!sat[k]) all=0; if(all) break; } }
        if(!generates(gres,ng,ordk)){ fail=1; why="no G"; }
        for(int k=0;k<ng && !fail;k++) if(is_unit_T(ga[k],gb[k])!=1){ fail=1; why="G not unit"; }
      }
      ivg=iv; nA_g=nA; ares_g=ares; ng_g=ng; for(int k=0;k<ng;k++){ gres_g[k]=gres[k]; ga_g[k]=ga[k]; gb_g[k]=gb[k]; }
      /* T2, with repair: a failing link c -> c g is fixed by re-choosing the representative of
         c g (or of c) so that every link touching that class is certified */
      if(!fail){
        int nbad=0;
        for(int k=0;k<ng && !fail;k++){
          for(ll c=1;c<NC;c++){ if(tabA[c]<0) continue;
            int r = link_ok(c, k);
            if(r==1) statT2fac++;
            if(r) continue;
            nbad++;
            ll c2 = rmul(c, gres[k]);
            if(repair(c2) || repair(c)) { statT2rep++; continue; }
            if(getenv("K2DEBUG")){ fprintf(stderr,"T2 fail p=%lld ng=%d g=",Rp,ng); for(int kk=0;kk<ng;kk++) fprintf(stderr,"(%lld,%lld) ",ga[kk],gb[kk]);
              ll c2x=rmul(c,gres[k]); fprintf(stderr," c=%lld rep=(%d,%d)/(%d,%d) c2 rep=(%d,%d)/(%d,%d) nbad=%d\n",c,Ea[tabA[c]],Eb[tabA[c]],Ea[tabG[c]],Eb[tabG[c]],Ea[tabA[c2x]],Eb[tabA[c2x]],Ea[tabG[c2x]],Eb[tabG[c2x]],nbad); }
            fail=1; why="T2"; break; } }
      }
      tPh[2]+=nowt()-th0; th0=nowt();
      /* T1 */
      for(int k=-1; k<nAg+nI && !fail; k++){
        ll wa, wb;
        if(k==-1){ wa=-1; wb=0; }
        else if(k<nAg){ wa=Aga[k]; wb=Agb[k]; }
        else { int j=k-nAg; if(!inS[j] || I[j].norm<=QA || I[j].type==3) continue; wa=Xa[j]; wb=Xb[j]; }
        ll c = res_of(wa,wb); if(c==0){ fail=1; why="W in v"; break; }
        ll al_a=Ea[tabA[c]], al_b=Eb[tabA[c]], gm_a=Ea[tabG[c]], gm_b=Eb[tabG[c]];
        ll da = wa*gm_a - D*wb*gm_b - al_a, db = wa*gm_b + wb*gm_a - al_b;
        int r = cert_ok(da,db,iv);
        if(r==2){ statAutoT1++; continue; }
        if(r==1){ statFacT1++; continue; }
        /* fallback: other gamma, alpha = amap[c * beta(gamma)], plus link (alpha/gamma) -> rep */
        int done=0;
        for(ll j=0;j<nA && j<4000 && !done;j++){ if(!ares[j]) continue;
          ll need_r = rmul(c, ares[j]); int ia = amap[need_r]; if(ia<0) continue;
          ll xa = wa*Ea[j] - D*wb*Eb[j] - Ea[ia], xb = wa*Eb[j] + wb*Ea[j] - Eb[ia];
          if(!cert_ok(xa,xb,iv)) continue;
          /* (alpha/gamma) / (al/gm):  alpha*gm - gamma*al */
          ll ya = (ll)Ea[ia]*gm_a - D*(ll)Eb[ia]*gm_b - ((ll)Ea[j]*al_a - D*(ll)Eb[j]*al_b);
          ll yb = (ll)Ea[ia]*gm_b + (ll)Eb[ia]*gm_a - ((ll)Ea[j]*al_b + (ll)Eb[j]*al_a);
          if(!cert_ok(ya,yb,iv)) continue;
          done=1; statFbT1++; }
        if(!done){ fail=1; why="T1 hard";
          if(getenv("K2DEBUG")){ i128 N0=normx(da,db); int hits=0, c1=0;
            for(ll j=0;j<nA && j<4000;j++){ if(!ares[j]) continue; int ia=amap[rmul(c,ares[j])]; if(ia<0) continue; hits++;
              ll xa = wa*Ea[j] - D*wb*Eb[j] - Ea[ia], xb = wa*Eb[j] + wb*Ea[j] - Eb[ia]; if(cert_ok(xa,xb,iv)) c1++;
              ll gm_a=Ea[tabG[c]], gm_b=Eb[tabG[c]], al_a=Ea[tabA[c]], al_b=Eb[tabA[c]];
              ll ya = (ll)Ea[ia]*gm_a - D*(ll)Eb[ia]*gm_b - ((ll)Ea[j]*al_a - D*(ll)Eb[j]*al_b);
              ll yb = (ll)Ea[ia]*gm_b + (ll)Eb[ia]*gm_a - ((ll)Ea[j]*al_b + (ll)Eb[j]*al_a);
              if(hits<4) fprintf(stderr,"  link2: N/p^2=%.3f cert=%d  N%%p=%lld res(alpha)=%lld c*res(gamma)=%lld\n", (double)normx(ya,yb)/((double)Rp*Rp), cert_ok(ya,yb,iv), (ll)(normx(ya,yb)%Rp), res_of(Ea[ia],Eb[ia]), rmul(c,res_of(Ea[j],Eb[j]))); }
            fprintf(stderr,"T1h fail p=%lld w=(%lld,%lld) N(w)/p=%.1f rep=(%d,%d)/(%d,%d) N(delta)/p=%.3e hits=%d cert1ok=%d nA=%lld\n", Rp, wa, wb, (double)normx(wa,wb)/Rp,
              Ea[tabA[c]],Eb[tabA[c]],Ea[tabG[c]],Eb[tabG[c]], (double)N0/(double)Rp, hits, c1, nA); } }
      }
      tPh[3]+=nowt()-th0;
      free(ares); free(ainv);
    }
    if(first) tPh[0]+=nowt()-t0;
    if(fail){ inS[iv]=1; nfail++; printf("KEEP ideal %d p=%lld r=%lld N=%lld type=%d first=%d (%s)\n", iv, v.p, v.r, v.norm, v.type, first, why); fflush(stdout); }
    else { nrem++; }
    if(nrem % logevery == 0 && !fail){ fprintf(stderr,"removed %lld, now N=%lld fails=%d  T1 auto/fac/fb=%lld/%lld/%lld T2fac=%lld T2rep=%lld ratrep=%lld factor calls=%lld  times first=%.1f table=%.1f T2=%.1f hardT1=%.1f\n", nrem, v.norm, nfail, statAutoT1, statFacT1, statFbT1, statT2fac, statT2rep, statRatRep, nfactor_calls, tPh[0],tPh[1],tPh[2],tPh[3]); }
  }
  int cnt=0; for(int i=0;i<nI;i++) if(inS[i]) cnt++;
  printf("DONE removed=%lld kept_failures=%d remaining=%d (all ideals of norm < %lld remain)\n", nrem, nfail, cnt, STOP);
  printf("FAILED:"); /* already printed as KEEP lines */ printf("\n");
  return 0;
}
