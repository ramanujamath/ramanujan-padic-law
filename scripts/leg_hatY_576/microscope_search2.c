/* Generalized two-endpoint ("microscope") deformation search for Leg32 at 1/576.
 *
 * Two forms of the same quantity (Corollary cor:leg576single and Proposition prop:leg576Wdouble):
 *   form W: W(h) = sum_{0<=j<M<=h} Pi_M T(M,j),
 *           T(M,j) = 4^M (M-1)!^2/(j!(2M-1-j)!) C(2j,j)(-1/2)^j;   indices (a,b) = (M,j)
 *   form S: S(h) = sum_{1<=M<=k<=h} tau_k Pi_M (M-1)!^2/((1/2)_M)^2,
 *           tau_k = (3k+1)(-8)^k ((1/2)_k/k!)^3;                       indices (a,b) = (k,M)
 * with Pi_M = (-h)_M/(1/2)_M = (1/2 + lambda0 * p/2)_M/(1/2)_M at lambda0 = -1, p = 2h+1.
 *
 * Deformation:  g(u) = sum base(a,b) * (1/2 + lambda0(u) p/2)_M/(1/2)_M * prod_i ((c_i + m_i(2u-1) p/2)_{n_i}/(c_i)_{n_i})^{+-1},
 *   lambda0(u) = -1 + m0(2u-1); so g(1/2) is the undeformed sum. If g is p-integral as a polynomial in up,
 *   g(1/2) == (g(0)+g(1))/2 (mod p^2): closed forms for both endpoints would give the mod p^2 value.
 * Factor parameters: c in {1/2, 1, 3/2}; m in {+-1..+-MMAX}; numerator or denominator; index type:
 *   form W: M, j, M-1-j, M-1, h-M, h-j, 2M-1-j
 *   form S: k, M, k-M, h-k, h-M, M-1, k+M
 * Tests on G(h) = g(0), g(1), h = 1..NH, modulo P = 2^61-1:
 *   hypergeometric: A(h)G(h+1) = B(h)G(h), deg <= DEG1;   order 2: deg <= DEG2 (weak: H_h passes it).
 * A candidate is reported if an endpoint is hypergeometric or both endpoints have order <= 2.
 * Speed: a table of inverses of small integers (no modular inversion in the loops); an early filter
 *   (order-2 test of g(0) on h <= NHS) before the full evaluation; OpenMP over the first factor.
 *
 * Build: gcc -O3 -march=native -fopenmp -o microscope_search2 microscope_search2.c
 * Run:   ./microscope_search2 FORM(W|S) NFAC(0..3) MMAX M0MAX [NH=30] [DEG1=6] [DEG2=4]
 *        ./microscope_search2 S selftest      (prints S(h) mod P, h=1..8)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef unsigned long long u64;
typedef __uint128_t u128;
static const u64 P = 2305843009213693951ULL;
static inline u64 addm(u64 a, u64 b) { u64 s = a + b; return s >= P ? s - P : s; }
static inline u64 subm(u64 a, u64 b) { return a >= b ? a - b : a + P - b; }
static inline u64 mulm(u64 a, u64 b) { u128 z = (u128)a * b; u64 s = (u64)(z & P) + (u64)(z >> 61); return s >= P ? s - P : s; }
static u64 powm(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; }
static inline u64 invm(u64 a) { return powm(a, P - 2); }
static inline u64 fromll(long long x) { return x >= 0 ? (u64)x % P : P - ((u64)(-x) % P); }

#define MAXH 48
#define TAB (3 * MAXH + 8)
#define KINV (16 * MAXH + 64)
static u64 invtab[2 * KINV + 1];
static inline u64 invint(long long x) { return invtab[x + KINV]; }

static int FORM = 1, NH = 30, DEG1 = 6, DEG2 = 4, NHS = 18;
static u64 Base[MAXH + 2][MAXH + 2]; /* Base[a][b] */

typedef struct { int C2, nt, m, den; } Fac;
static Fac FIX[4]; static int NFIX = 0;  /* fixed factors: m holds the fixed lambda */
static const char *ntW[7] = {"M", "j", "M-1-j", "M-1", "h-M", "h-j", "2M-1-j"};
static const char *ntS[7] = {"k", "M", "k-M", "h-k", "h-M", "M-1", "k+M"};

static inline int nidx(int nt, int a, int b, int h) {
    if (FORM == 0) { int M = a, j = b; switch (nt) { case 0: return M; case 1: return j; case 2: return M - 1 - j; case 3: return M - 1; case 4: return h - M; case 5: return h - j; default: return 2 * M - 1 - j; } }
    else { int k = a, M = b; switch (nt) { case 0: return k; case 1: return M; case 2: return k - M; case 3: return h - k; case 4: return h - M; case 5: return M - 1; default: return k + M; } }
}

/* out[n] = prod_{i<n} (C2 + L(2h+1) + 2i)/(C2 + 2i), n = 0..len, or the inverse (den); dead entries -> 0 */
static void poch(int C2, int L, int h, int len, u64 *out, int inv) {
    out[0] = 1; int dead = 0;
    for (int i = 0; i < len; i++) {
        long long num = C2 + (long long)L * (2 * h + 1) + 2LL * i, den = C2 + 2LL * i;
        u64 r;
        if (!inv) r = num == 0 ? 0 : mulm(fromll(num), invint(den));
        else { if (num == 0) dead = 1; r = dead ? 0 : mulm(fromll(den), invint(num)); }
        out[i + 1] = mulm(out[i], r);
    }
}

/* g at endpoint e in {0,1}; e = 2 means u = 1/2 (undeformed); returns 0 if a denominator vanishes */
static int eval_g(int h, int m0, const Fac *f, int nf, int e, u64 *val) {
    u64 tPi[TAB], tF[7][TAB];
    Fac ff[7]; int nff = 0;
    int s2 = e == 2 ? 0 : 2 * e - 1;              /* 2u-1 */
    int len = 2 * h + 2;
    poch(1, -1 + m0 * s2, h, len, tPi, 0);
    for (int k = 0; k < nf; k++) { ff[nff] = f[k]; poch(f[k].C2, f[k].m * s2, h, len, tF[nff], f[k].den); nff++; }
    for (int k = 0; k < NFIX; k++) { ff[nff] = FIX[k]; poch(FIX[k].C2, FIX[k].m, h, len, tF[nff], FIX[k].den); nff++; }
    f = ff; nf = nff;
    u64 s = 0;
    if (FORM == 0) {
        for (int M = 1; M <= h; M++) { u64 pi = tPi[M]; if (!pi) continue;
            for (int j = 0; j < M; j++) { u64 t = mulm(Base[M][j], pi);
                for (int k = 0; k < nf && t; k++) { u64 v = tF[k][nidx(f[k].nt, M, j, h)]; if (f[k].den && !v) return 0; t = mulm(t, v); }
                s = addm(s, t); } }
    } else {
        for (int kk = 1; kk <= h; kk++) for (int M = 1; M <= kk; M++) { u64 pi = tPi[M]; if (!pi) continue;
            u64 t = mulm(Base[kk][M], pi);
            for (int k = 0; k < nf && t; k++) { u64 v = tF[k][nidx(f[k].nt, kk, M, h)]; if (f[k].den && !v) return 0; t = mulm(t, v); }
            s = addm(s, t); }
    }
    *val = s; return 1;
}

static int has_kernel(u64 *mat, int nrows, int ncols) {
    int r = 0;
    for (int c = 0; c < ncols && r < nrows; c++) {
        int piv = -1; for (int i = r; i < nrows; i++) if (mat[i * ncols + c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int k = 0; k < ncols; k++) { u64 t = mat[r * ncols + k]; mat[r * ncols + k] = mat[piv * ncols + k]; mat[piv * ncols + k] = t; }
        u64 iv = invm(mat[r * ncols + c]);
        for (int k = c; k < ncols; k++) mat[r * ncols + k] = mulm(mat[r * ncols + k], iv);
        for (int i = 0; i < nrows; i++) if (i != r && mat[i * ncols + c]) { u64 fc = mat[i * ncols + c];
            for (int k = c; k < ncols; k++) mat[i * ncols + k] = subm(mat[i * ncols + k], mulm(fc, mat[r * ncols + k])); }
        r++;
    }
    return r < ncols;
}
static int rec_test(const u64 *G, int ord, int deg, int nh) {
    int ncols = (ord + 1) * (deg + 1), nrows = nh - ord;
    if (nrows < ncols + 4) return -1;
    u64 mat[64 * 64];
    for (int i = 0; i < nrows; i++) { int h = i + 1;
        for (int t = 0; t <= ord; t++) { u64 hp = 1; for (int d = 0; d <= deg; d++) { mat[i * ncols + t * (deg + 1) + d] = mulm(hp, G[h + t]); hp = mulm(hp, (u64)h); } } }
    return has_kernel(mat, nrows, ncols);
}

static void desc(const Fac *f, int nf, int m0, char *buf) {
    int o = sprintf(buf, "%s Pi:m0=%d", FORM ? "S" : "W", m0);
    for (int k = 0; k < nf; k++) o += sprintf(buf + o, " %s(%d/2,%s,m=%d)", f[k].den ? "den" : "num", f[k].C2, FORM ? ntS[f[k].nt] : ntW[f[k].nt], f[k].m);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s W|S NFAC MMAX M0MAX [NH DEG1 DEG2] | W|S selftest\n", argv[0]); return 1; }
    FORM = argv[1][0] == 'S';
    if (getenv("FIX")) { char *str = strdup(getenv("FIX")), *tok = strtok(str, ";");
        while (tok && NFIX < 4) { Fac x; if (sscanf(tok, "%d,%d,%d,%d", &x.C2, &x.nt, &x.m, &x.den) == 4) FIX[NFIX++] = x; tok = strtok(NULL, ";"); }
        fprintf(stderr, "fixed factors: %d\n", NFIX); }
    for (long long x = -KINV; x <= KINV; x++) invtab[x + KINV] = x ? invm(fromll(x)) : 0;
    /* base tables */
    static u64 fact[4 * MAXH], ifact[4 * MAXH];
    fact[0] = 1; for (int i = 1; i < 4 * MAXH; i++) fact[i] = mulm(fact[i - 1], (u64)i);
    for (int i = 0; i < 4 * MAXH; i++) ifact[i] = invm(fact[i]);
    u64 halfp[MAXH + 2]; halfp[0] = 1; for (int i = 1; i <= MAXH + 1; i++) halfp[i] = mulm(halfp[i - 1], mulm(fromll(2 * i - 1), invint(2))); /* (1/2)_i */
    if (!FORM) {
        u64 mh = invm(fromll(-2));
        for (int M = 1; M <= MAXH; M++) for (int j = 0; j < M; j++) {
            u64 t = mulm(powm(4, M), mulm(fact[M - 1], fact[M - 1]));
            t = mulm(t, mulm(ifact[j], ifact[2 * M - 1 - j]));
            t = mulm(t, mulm(mulm(fact[2 * j], mulm(ifact[j], ifact[j])), powm(mh, j)));
            Base[M][j] = t; }
    } else {
        for (int k = 1; k <= MAXH; k++) { u64 r = mulm(halfp[k], ifact[k]); u64 tau = mulm(fromll(3 * k + 1), mulm(powm(fromll(-8), k), mulm(r, mulm(r, r))));
            for (int M = 1; M <= k; M++) { u64 e = mulm(mulm(fact[M - 1], fact[M - 1]), invm(mulm(halfp[M], halfp[M]))); Base[k][M] = mulm(tau, e); } }
    }
    if (!strcmp(argv[2], "selftest")) { for (int h = 1; h <= 8; h++) { u64 v; eval_g(h, 0, NULL, 0, 2, &v); printf("%d %llu\n", h, v); } return 0; }
    int NFAC = atoi(argv[2]), MMAX = atoi(argv[3]), M0MAX = atoi(argv[4]);
    if (argc > 5) NH = atoi(argv[5]); if (argc > 6) DEG1 = atoi(argv[6]); if (argc > 7) DEG2 = atoi(argv[7]);
    if (NH + 2 > MAXH) { fprintf(stderr, "NH too large\n"); return 1; }
    Fac F[2000]; int nF = 0;
    for (int c = 1; c <= 3; c++) for (int nt = 0; nt < 7; nt++) for (int m = -MMAX; m <= MMAX; m++) if (m) for (int d = 0; d < 2; d++) F[nF++] = (Fac){c, nt, m, d};
    long total = 0, surv = 0, hits = 0;
    int nm0 = 2 * M0MAX + 1;
    /* enumerate subsets of size NFAC (0..3) of F, times m0 */
    long outer = (long)nm0 * (NFAC >= 1 ? nF : 1);
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total, surv, hits)
    for (long idx = 0; idx < outer; idx++) {
        int m0 = (int)(idx / (NFAC >= 1 ? nF : 1)) - M0MAX, i1 = NFAC >= 1 ? (int)(idx % nF) : -1;
        u64 G0[MAXH + 2], G1[MAXH + 2];
        int i2lo = NFAC >= 2 ? i1 + 1 : nF, i2hi = NFAC >= 2 ? nF : nF + 1;
        for (int i2 = i2lo; i2 < i2hi; i2++) {
            int i3lo = NFAC >= 3 ? i2 + 1 : nF, i3hi = NFAC >= 3 ? nF : nF + 1;
            for (int i3 = i3lo; i3 < i3hi; i3++) {
                Fac f[3]; int nf = 0;
                if (i1 >= 0) f[nf++] = F[i1];
                if (NFAC >= 2) f[nf++] = F[i2];
                if (NFAC >= 3) f[nf++] = F[i3];
                total++;
                int ok = 1;
                for (int h = 1; h <= NHS + 1 && ok; h++) if (!eval_g(h, m0, f, nf, 0, &G0[h])) ok = 0;
                if (!ok) continue;
                int z = 1; for (int h = 1; h <= NHS; h++) if (G0[h]) { z = 0; break; }
                if (z) continue;
                /* early filter: keep if g(0) has order <= 2 on the short range, or g(1) does */
                int pass0 = rec_test(G0, 2, 3, NHS) == 1;
                int pass1 = 0;
                if (!pass0) {
                    for (int h = 1; h <= NHS + 1 && ok; h++) if (!eval_g(h, m0, f, nf, 1, &G1[h])) ok = 0;
                    if (!ok) continue;
                    pass1 = rec_test(G1, 2, 3, NHS) == 1;
                    if (!pass1) continue;
                }
                surv++;
                for (int h = 1; h <= NH + 1 && ok; h++) { if (!eval_g(h, m0, f, nf, 0, &G0[h])) ok = 0; else if (!eval_g(h, m0, f, nf, 1, &G1[h])) ok = 0; }
                if (!ok) continue;
                int h0 = rec_test(G0, 1, DEG1, NH), h1 = rec_test(G1, 1, DEG1, NH), r0 = rec_test(G0, 2, DEG2, NH), r1 = rec_test(G1, 2, DEG2, NH);
                char buf[256]; desc(f, nf, m0, buf);
                int hit = h0 == 1 || h1 == 1 || (r0 == 1 && r1 == 1);
                if (hit) hits++;
                #pragma omp critical
                { printf("%s %s | g(0): hyp=%d ord2=%d | g(1): hyp=%d ord2=%d%s\n", hit ? "HIT" : "SURV", buf, h0, r0, h1, r1,
                         (h0 == 1 && h1 == 1) ? "  <<< BOTH HYPERGEOMETRIC" : ""); fflush(stdout); }
            }
        }
    }
    fprintf(stderr, "form %s, factors %d, m in +-1..%d, m0 in -%d..%d: candidates %ld, filter survivors %ld, hits %ld\n",
            FORM ? "S" : "W", NFAC, MMAX, M0MAX, M0MAX, total, surv, hits);
    return 0;
}
