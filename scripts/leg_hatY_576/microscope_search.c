/* Search for a "creative microscoping" deformation of the Leg32 1/576 double sum
 *
 *   W(h) = sum_{0<=j<M<=h} Pi_M T(M,j),   Pi_M = (-h)_M/(1/2)_M,
 *   T(M,j) = 4^M (M-1)!^2 / (j! (2M-1-j)!) * C(2j,j) (-1/2)^j        (prop:leg576Wdouble(2)).
 *
 * A candidate deformation is
 *   g(u) = sum_{j<M<=h} T(M,j) * prod_i (a_i + lambda_i(u) (h+1/2))_{n_i} / (a_i)_{n_i}   (^ +-1)
 * with lambda_i linear in u, chosen so that g(1/2) = W(h) exactly:
 *   - the factor Pi_M:      a=1/2, n=M, lambda(u) = -1 + m0 (2u-1),  m0 in {-1,0,1}, numerator;
 *   - up to two extra factors: a in {1/2,1,3/2}, n in {M, j, M-1-j, M-1}, lambda(u) = m (2u-1),
 *     m in {-2,-1,1,2}, in numerator or denominator (they equal 1 at u = 1/2).
 * If g is a polynomial in u with p-integral coefficients (in the variable y = u p), then
 *   g(1/2) == (g(0) + g(1)) / 2   (mod p^2),
 * so a deformation whose two endpoints g(0), g(1) have closed forms in h settles (W_p).
 * For every candidate we compute G0(h) = g(0), G1(h) = g(1) for h = 1..NH modulo P = 2^61-1
 * and test each for (i) a first-order recurrence A(h)G(h+1) = B(h)G(h) with deg A, B <= DEG1
 * (hypergeometric closed form) and (ii) a recurrence of order 2 with degree <= DEG2.
 * Output: one line per candidate where some endpoint passes a test, with the test results.
 *
 * Build: gcc -O3 -march=native -o microscope_search microscope_search.c
 * Run:   ./microscope_search [NH=30] [DEG1=6] [DEG2=4]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

typedef unsigned long long u64;
typedef __uint128_t u128;
static const u64 P = 2305843009213693951ULL; /* 2^61 - 1 */

static inline u64 addm(u64 a, u64 b) { u64 s = a + b; return s >= P ? s - P : s; }
static inline u64 subm(u64 a, u64 b) { return a >= b ? a - b : a + P - b; }
static inline u64 mulm(u64 a, u64 b) {
    u128 z = (u128)a * b;
    u64 lo = (u64)(z & P), hi = (u64)(z >> 61);
    u64 s = lo + hi;
    return s >= P ? s - P : s;
}
static u64 powm(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; }
static inline u64 invm(u64 a) { return powm(a, P - 2); }
static inline u64 fromll(long long x) { return x >= 0 ? (u64)x % P : P - ((u64)(-x) % P); }

#define MAXH 64
static int NH = 30, DEG1 = 6, DEG2 = 4;

/* factor descriptor */
typedef struct { int A2; int ntype; int m; int den; } Fac; /* a = A2/2; ntype 0:M 1:j 2:M-1-j 3:M-1 4:h-M 5:h-j 6:2M-1-j */

/* T(M,j) for all h share the same table (independent of h) */
static u64 Ttab[MAXH + 1][MAXH + 1];

/* inverses of all small integers |x| <= KINV, filled once in main */
#define KINV (8 * MAXH + 16)
static u64 invtab[2 * KINV + 1];
static inline u64 invint(long long x) { return invtab[x + KINV]; }

/* out[n] = prod_{i<n} (A2 + L(2h+1) + 2i) / (A2 + 2i) for n = 0..2h+1, or its inverse when inv = 1
   (then a zero numerator factor makes all later entries 0, which the caller treats as invalid) */
static void poch_table(int A2, int L, int h, u64 *out, int inv) {
    out[0] = 1;
    int dead = 0;
    for (int i = 0; i < 2 * h + 1; i++) {
        long long num = (long long)A2 + (long long)L * (2 * h + 1) + 2LL * i;
        long long den = (long long)A2 + 2LL * i;
        u64 r;
        if (!inv) r = num == 0 ? 0 : mulm(fromll(num), invint(den));
        else { if (num == 0) dead = 1; r = dead ? 0 : mulm(fromll(den), invint(num)); }
        out[i + 1] = mulm(out[i], r);
    }
}

/* evaluate g at endpoint e (0 -> u=0, 1 -> u=1) for given h; returns 0 if a denominator vanishes */
static int eval_g(int h, int m0, const Fac *f, int nf, int e, u64 *val) {
    u64 tabPi[2 * MAXH + 4], tabF[3][2 * MAXH + 4];
    int Lpi = -1 + m0 * (2 * e - 1);
    poch_table(1, Lpi, h, tabPi, 0);
    int zeroden[3] = {0, 0, 0};
    for (int k = 0; k < nf; k++) {
        poch_table(f[k].A2, f[k].m * (2 * e - 1), h, tabF[k], f[k].den);
        zeroden[k] = f[k].den;
    }
    u64 s = 0;
    for (int M = 1; M <= h; M++) {
        u64 base = tabPi[M];
        if (!base) continue;
        for (int j = 0; j < M; j++) {
            u64 t = mulm(Ttab[M][j], base);
            for (int k = 0; k < nf; k++) {
                int nt = f[k].ntype;
                int n = nt == 0 ? M : nt == 1 ? j : nt == 2 ? M - 1 - j : nt == 3 ? M - 1 : nt == 4 ? h - M : nt == 5 ? h - j : 2 * M - 1 - j;
                u64 v = tabF[k][n];
                if (zeroden[k] && !v) return 0;
                t = mulm(t, v);
                if (!t) break;
            }
            s = addm(s, t);
        }
    }
    *val = s;
    return 1;
}

/* nullspace test: does a nonzero vector c satisfy sum_k c_k * row_i[k] = 0 for all rows? (rank < ncols) */
static int has_kernel(u64 *mat, int nrows, int ncols) {
    int r = 0;
    for (int c = 0; c < ncols && r < nrows; c++) {
        int piv = -1;
        for (int i = r; i < nrows; i++) if (mat[i * ncols + c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int k = 0; k < ncols; k++) { u64 t = mat[r * ncols + k]; mat[r * ncols + k] = mat[piv * ncols + k]; mat[piv * ncols + k] = t; }
        u64 iv = invm(mat[r * ncols + c]);
        for (int k = c; k < ncols; k++) mat[r * ncols + k] = mulm(mat[r * ncols + k], iv);
        for (int i = 0; i < nrows; i++) if (i != r && mat[i * ncols + c]) {
            u64 fct = mat[i * ncols + c];
            for (int k = c; k < ncols; k++) mat[i * ncols + k] = subm(mat[i * ncols + k], mulm(fct, mat[r * ncols + k]));
        }
        r++;
    }
    return r < ncols;
}

/* recurrence test of order ord, degree deg on G[1..NH]: sum_{t=0..ord} poly_t(h) G(h+t) = 0 */
static int rec_test_n(const u64 *G, int ord, int deg, int nh) {
    int ncols = (ord + 1) * (deg + 1);
    int nrows = nh - ord;
    if (nrows < ncols + 4) return -1; /* not enough data */
    u64 mat[64 * 64];
    for (int i = 0; i < nrows; i++) {
        int h = i + 1;
        for (int t = 0; t <= ord; t++) {
            u64 hp = 1;
            for (int d = 0; d <= deg; d++) { mat[i * ncols + t * (deg + 1) + d] = mulm(hp, G[h + t]); hp = mulm(hp, (u64)h); }
        }
    }
    return has_kernel(mat, nrows, ncols);
}

static int rec_test(const u64 *G, int ord, int deg) { return rec_test_n(G, ord, deg, NH); }

static int is_zero_seq(const u64 *G) { for (int h = 1; h <= NH; h++) if (G[h]) return 0; return 1; }

static void desc(const Fac *f, int nf, int m0, char *buf) {
    static const char *nt[7] = {"M", "j", "M-1-j", "M-1", "h-M", "h-j", "2M-1-j"};
    int o = sprintf(buf, "Pi:m0=%d", m0);
    for (int k = 0; k < nf; k++)
        o += sprintf(buf + o, " %s(%d/2,%s,m=%d)", f[k].den ? "den" : "num", f[k].A2, nt[f[k].ntype], f[k].m);
}

int main(int argc, char **argv) {
    if (argc > 1) NH = atoi(argv[1]);
    if (argc > 2) DEG1 = atoi(argv[2]);
    if (argc > 3) DEG2 = atoi(argv[3]);
    if (NH + 2 > MAXH) { fprintf(stderr, "NH too large\n"); return 1; }
    for (long long x = -KINV; x <= KINV; x++) invtab[x + KINV] = x ? invm(fromll(x)) : 0;
    /* T(M,j) = 4^M (M-1)!^2/(j!(2M-1-j)!) C(2j,j)(-1/2)^j */
    static u64 fact[2 * MAXH + 2], ifact[2 * MAXH + 2];
    fact[0] = 1; for (int i = 1; i < 2 * MAXH + 2; i++) fact[i] = mulm(fact[i - 1], (u64)i);
    for (int i = 0; i < 2 * MAXH + 2; i++) ifact[i] = invm(fact[i]);
    u64 mhalf = invm(fromll(-2));
    for (int M = 1; M <= NH + 1; M++) for (int j = 0; j < M; j++) {
        u64 t = mulm(powm(4, M), mulm(fact[M - 1], fact[M - 1]));
        t = mulm(t, mulm(ifact[j], ifact[2 * M - 1 - j]));
        u64 c2j = mulm(fact[2 * j], mulm(ifact[j], ifact[j]));
        t = mulm(t, mulm(c2j, powm(mhalf, j)));
        Ttab[M][j] = t;
    }
    if (argc > 4 && !strcmp(argv[4], "selftest")) { /* print W(h) mod P for h = 1..10 */
        for (int h = 1; h <= 10; h++) { u64 v; eval_g(h, 0, NULL, 0, 0, &v); printf("%d %llu\n", h, v); }
        return 0;
    }
    if (argc > 4 && !strcmp(argv[4], "controls")) { /* the tests must accept known closed forms */
        u64 G[MAXH + 2];
        for (int h = 1; h <= NH + 1; h++) G[h] = mulm(subm(powm(9, h), 1), invm(2 * h + 1));
        printf("(9^h-1)/(2h+1): hyp=%d ord2=%d\n", rec_test(G, 1, DEG1), rec_test(G, 2, DEG2));
        for (int h = 1; h <= NH + 1; h++) { u64 c = 1; for (int i = 1; i <= h; i++) c = mulm(c, mulm(2 * (2 * i - 1), invm(i))); G[h] = c; }
        printf("C(2h,h): hyp=%d ord2=%d\n", rec_test(G, 1, DEG1), rec_test(G, 2, DEG2));
        for (int h = 1; h <= NH + 1; h++) G[h] = addm(powm(2, h), powm(3, h));
        printf("2^h+3^h: hyp=%d ord2=%d\n", rec_test(G, 1, DEG1), rec_test(G, 2, DEG2));
        for (int h = 1; h <= NH + 1; h++) { u64 hh=0; for (int i=1;i<=h;i++) hh=addm(hh, invm(i)); G[h]=hh; }
        printf("H_h (not closed): hyp=%d ord2=%d\n", rec_test(G, 1, DEG1), rec_test(G, 2, DEG2));
        return 0;
    }
    if (argc > 4 && !strcmp(argv[4], "triples")) {
        Fac F3[400]; int n3 = 0;
        int A2s3[3] = {1, 2, 3}, ms3[4] = {-2, -1, 1, 2};
        for (int a = 0; a < 3; a++) for (int nt = 0; nt < 7; nt++) for (int mi = 0; mi < 4; mi++) for (int d = 0; d < 2; d++)
            F3[n3++] = (Fac){A2s3[a], nt, ms3[mi], d};
        const int NHS = 18; long hits = 0, survivors = 0, total = 0;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:hits, survivors, total)
        for (int idx = 0; idx < 5 * n3; idx++) {
            int m0 = idx / n3 - 2, i1 = idx % n3;
            u64 G0[MAXH + 2], G1[MAXH + 2];
            for (int i2 = i1 + 1; i2 < n3; i2++) for (int i3 = i2 + 1; i3 < n3; i3++) {
                Fac f[3] = {F3[i1], F3[i2], F3[i3]};
                total++;
                int ok = 1;
                for (int h = 1; h <= NHS + 1 && ok; h++) if (!eval_g(h, m0, f, 3, 0, &G0[h])) ok = 0;
                if (!ok) continue;
                int z = 1; for (int h = 1; h <= NHS; h++) if (G0[h]) { z = 0; break; }
                if (z) continue;
                if (rec_test_n(G0, 2, 3, NHS) != 1) continue;        /* cheap filter on g(0) */
                survivors++;
                for (int h = NHS + 2; h <= NH + 1 && ok; h++) if (!eval_g(h, m0, f, 3, 0, &G0[h])) ok = 0;
                for (int h = 1; h <= NH + 1 && ok; h++) if (!eval_g(h, m0, f, 3, 1, &G1[h])) ok = 0;
                if (!ok) continue;
                int h0 = rec_test(G0, 1, DEG1), h1 = rec_test(G1, 1, DEG1), r0 = rec_test(G0, 2, DEG2), r1 = rec_test(G1, 2, DEG2);
                if (getenv("SHOWSURV")) { char b2[256]; desc(f, 3, m0, b2);
                    #pragma omp critical
                    { printf("SURV %s | g(0): hyp=%d ord2=%d | g(1): hyp=%d ord2=%d\n", b2, h0, r0, h1, r1); fflush(stdout); } }
                if (h0 == 1 || h1 == 1 || (r0 == 1 && r1 == 1)) {
                    char buf[256]; desc(f, 3, m0, buf); hits++;
                    #pragma omp critical
                    { printf("HIT %s | g(0): hyp=%d ord2=%d | g(1): hyp=%d ord2=%d%s\n", buf, h0, r0, h1, r1,
                             (h0 == 1 && h1 == 1) ? "  <<< BOTH ENDPOINTS HYPERGEOMETRIC" : ""); fflush(stdout); }
                }
            }
        }
        fprintf(stderr, "triples: candidates %ld, survivors of the g(0) filter %ld, hits %ld\n", total, survivors, hits);
        return 0;
    }
    /* build factor list */
    Fac F[400]; int nF = 0;
    int A2s[3] = {1, 2, 3}, ms[4] = {-2, -1, 1, 2};
    for (int a = 0; a < 3; a++) for (int nt = 0; nt < 7; nt++) for (int mi = 0; mi < 4; mi++) for (int d = 0; d < 2; d++)
        F[nF++] = (Fac){A2s[a], nt, ms[mi], d};
    long ncand = 0, nhit = 0;
    u64 G0[MAXH + 2], G1[MAXH + 2];
    char buf[256];
    for (int m0 = -2; m0 <= 2; m0++) {
        for (int i1 = -1; i1 < nF; i1++) for (int i2 = i1; i2 < nF; i2++) {
            if (i1 == -1 && i2 != -1 && 0) continue;
            Fac f[2]; int nf = 0;
            if (i1 >= 0) f[nf++] = F[i1];
            if (i2 >= 0 && !(i1 == -1)) f[nf++] = F[i2];
            if (i1 == -1 && i2 >= 0) { f[0] = F[i2]; nf = 1; }
            if (i1 == -1 && i2 == -1) nf = 0;
            /* skip the trivially duplicated combinations: (i1=-1,i2) covers singles */
            if (i1 >= 0 && i2 == i1) continue;
            ncand++;
            int ok = 1;
            for (int h = 1; h <= NH + 1 && ok; h++) {
                if (!eval_g(h, m0, f, nf, 0, &G0[h])) ok = 0;
                else if (!eval_g(h, m0, f, nf, 1, &G1[h])) ok = 0;
            }
            if (!ok) continue;
            if (is_zero_seq(G0) || is_zero_seq(G1)) continue;
            int h0 = rec_test(G0, 1, DEG1), h1 = rec_test(G1, 1, DEG1);
            int r0 = rec_test(G0, 2, DEG2), r1 = rec_test(G1, 2, DEG2);
            if (h0 == 1 || h1 == 1 || (r0 == 1 && r1 == 1)) {
                nhit++;
                desc(f, nf, m0, buf);
                printf("HIT %s | g(0): hyp=%d ord2=%d | g(1): hyp=%d ord2=%d%s\n", buf, h0, r0, h1, r1,
                       (h0 == 1 && h1 == 1) ? "  <<< BOTH ENDPOINTS HYPERGEOMETRIC" : "");
                fflush(stdout);
            }
        }
    }
    fprintf(stderr, "candidates %ld, hits %ld\n", ncand, nhit);
    return 0;
}
