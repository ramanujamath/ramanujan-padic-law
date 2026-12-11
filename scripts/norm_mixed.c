/* norm_mixed.c - multistart search for Hesse sections in a general norm-form splitting
   D = c t F_e G1 G2^2 G3^3, Psi = kappa eta A1^2 A2 B^3 (notes, Subsection subsec:normform), d = 8k+3.
   Pipeline as norm163.c: double LM from random starts, short quad pass, dump of candidates (DUMP=file)
   for the high-precision refiner (refine163_worker.py with GS=g1,g2,g3 E=e).
   Build: gcc -O2 -march=native -o norm_mixed norm_mixed.c -lquadmath -lm
   Run:   ./norm_mixed d msign e g1 g2 g3 seed [max_starts] [cand_tol]
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <quadmath.h>
#include <time.h>
#define MAXD 160
#define MAXV 40
#define MAXR 320
typedef __float128 Q;
typedef __complex128 QC;
static struct { int d, k, g, n, msign, e, g1, g2, g3, l; Q rho, OM, ETA0, R3, F1, F0, F3; } P;
static int NV;
static int FIXED[MAXV];
#define REAL double
#define CPLX double complex
#define CREAL creal
#define CIMAG cimag
#define PMUL pmul_d
#define RESID resid_d
#define ALT alt_d
#include "pmul.h"
#include "norm_resid_mixed.h"
#undef REAL
#undef CPLX
#undef CREAL
#undef CIMAG
#undef PMUL
#undef RESID
#undef ALT
#define REAL Q
#define CPLX QC
#define CREAL crealq
#define CIMAG cimagq
#define PMUL pmul_q
#define RESID resid_q
#define ALT alt_q
#include "pmul.h"
#include "norm_resid_mixed.h"
static int F_d(const double *v, double *r) { return resid_d(v, r); }
static int F_q(const Q *v, Q *r) { return resid_q(v, r); }
static double norm_d(const double *r, int m) { double s = 0; for (int i = 0; i < m; i++) s += r[i] * r[i]; return sqrt(s); }
static Q norm_q(const Q *r, int m) { Q s = 0; for (int i = 0; i < m; i++) s += r[i] * r[i]; return sqrtq(s); }
/* solve A x = b (n x n, symmetric positive definite) by Cholesky; returns 0 on failure */
static int chol_solve(double *A, double *b, int n) {
    for (int j = 0; j < n; j++) {
        double s = A[j * n + j];
        for (int k = 0; k < j; k++) s -= A[j * n + k] * A[j * n + k];
        if (!(s > 0)) return 0;
        s = sqrt(s); A[j * n + j] = s;
        for (int i = j + 1; i < n; i++) {
            double t = A[i * n + j];
            for (int k = 0; k < j; k++) t -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = t / s;
        }
    }
    for (int i = 0; i < n; i++) { double t = b[i]; for (int k = 0; k < i; k++) t -= A[i * n + k] * b[k]; b[i] = t / A[i * n + i]; }
    for (int i = n - 1; i >= 0; i--) { double t = b[i]; for (int k = i + 1; k < n; k++) t -= A[k * n + i] * b[k]; b[i] = t / A[i * n + i]; }
    return 1;
}

/* Gaussian elimination with partial pivoting in quad: A (n x n), b */
static int gauss_q(Q *A, Q *b, int n) {
    for (int c = 0; c < n; c++) {
        int p = c; for (int i = c + 1; i < n; i++) if (fabsq(A[i * n + c]) > fabsq(A[p * n + c])) p = i;
        if (A[p * n + c] == 0) return 0;
        if (p != c) { for (int j = 0; j < n; j++) { Q t = A[c * n + j]; A[c * n + j] = A[p * n + j]; A[p * n + j] = t; } Q t = b[c]; b[c] = b[p]; b[p] = t; }
        for (int i = c + 1; i < n; i++) {
            Q f = A[i * n + c] / A[c * n + c];
            for (int j = c; j < n; j++) A[i * n + j] -= f * A[c * n + j];
            b[i] -= f * b[c];
        }
    }
    for (int i = n - 1; i >= 0; i--) { Q t = b[i]; for (int j = i + 1; j < n; j++) t -= A[i * n + j] * b[j]; b[i] = t / A[i * n + i]; }
    return 1;
}

/* Levenberg-Marquardt in double, forward-difference Jacobian */
static double lm_gen(int (*FF)(const double *, double *), int NVv, double *v, int maxit) {
    double r[MAXR], r2[MAXR], J[MAXR * MAXV], A[MAXV * MAXV], gr[MAXV], v2[MAXV];
    int m = FF(v, r); double f = norm_d(r, m), lam = 1e-3;
    for (int it = 0; it < maxit; it++) {
        for (int j = 0; j < NVv; j++) {
            if (0 && FIXED[j]) { for (int i = 0; i < m; i++) J[i * NVv + j] = 0; continue; }
            double h = 1e-7 * fmax(1.0, fabs(v[j])), s = v[j];
            v[j] = s + h; FF(v, r2); v[j] = s;
            for (int i = 0; i < m; i++) J[i * NVv + j] = (r2[i] - r[i]) / h;
        }
        for (int a = 0; a < NVv; a++) {
            double s = 0; for (int i = 0; i < m; i++) s += J[i * NVv + a] * r[i]; gr[a] = -s;
            for (int b = 0; b <= a; b++) { double t = 0; for (int i = 0; i < m; i++) t += J[i * NVv + a] * J[i * NVv + b]; A[a * NVv + b] = A[b * NVv + a] = t; }
        }
        int improved = 0;
        for (int tries = 0; tries < 12; tries++) {
            double M[MAXV * MAXV], dx[MAXV];
            memcpy(M, A, sizeof(double) * NVv * NVv); memcpy(dx, gr, sizeof(double) * NVv);
            for (int a = 0; a < NVv; a++) M[a * NVv + a] += lam * (A[a * NVv + a] + 1e-30);
            for (int a = 0; a < NVv; a++) if (0 && FIXED[a]) { for (int b = 0; b < NVv; b++) M[a * NVv + b] = M[b * NVv + a] = 0; M[a * NVv + a] = 1; dx[a] = 0; }
            if (chol_solve(M, dx, NVv)) {
                for (int a = 0; a < NVv; a++) v2[a] = v[a] + dx[a];
                FF(v2, r2); double f2 = norm_d(r2, m);
                if (f2 < f && isfinite(f2)) {
                    double rel = (f - f2) / f;
                    memcpy(v, v2, sizeof(double) * NVv); memcpy(r, r2, sizeof(double) * m); f = f2;
                    lam = fmax(lam / 5, 1e-15); improved = 1;
                    if (rel < 1e-12 && f < 1e-6) return f;
                    break;
                }
            }
            lam *= 8;
        }
        if (!improved || f < 1e-15) break;
    }
    return f;
}

static int ABANDON_IT = 3; static Q ABANDON_F = 1e-20Q;   /* env QIT, QF override */
/* Levenberg-Marquardt in quad (forward-difference Jacobian, h ~ 1e-16); returns final residual.
   Genuine solutions converge to ~1e-30; near-solutions stall near e^{-pi sqrt d}. */
static Q refine_q(Q *v, int maxit) {
    Q r[MAXR], r2[MAXR], J[MAXR * MAXV], A[MAXV * MAXV], gr[MAXV], v2[MAXV];
    int m = F_q(v, r); Q f = norm_q(r, m), lam = 1e-24Q;
    for (int it = 0; it < maxit; it++) {
        for (int j = 0; j < NV; j++) {
            Q h = 1e-16Q * fmaxq(1.0Q, fabsq(v[j])), s = v[j];
            v[j] = s + h; F_q(v, r2); v[j] = s;
            for (int i = 0; i < m; i++) J[i * NV + j] = (r2[i] - r[i]) / h;
        }
        for (int a = 0; a < NV; a++) {
            Q t0 = 0; for (int i = 0; i < m; i++) t0 += J[i * NV + a] * r[i]; gr[a] = -t0;
            for (int c = 0; c <= a; c++) { Q t = 0; for (int i = 0; i < m; i++) t += J[i * NV + a] * J[i * NV + c]; A[a * NV + c] = A[c * NV + a] = t; }
        }
        int improved = 0;
        for (int tries = 0; tries < 10; tries++) {
            Q M[MAXV * MAXV], dx[MAXV];
            memcpy(M, A, sizeof(Q) * NV * NV); memcpy(dx, gr, sizeof(Q) * NV);
            for (int a = 0; a < NV; a++) M[a * NV + a] += lam * A[a * NV + a];
            if (gauss_q(M, dx, NV)) {
                for (int a = 0; a < NV; a++) v2[a] = v[a] + dx[a];
                F_q(v2, r2); Q f2 = norm_q(r2, m);
                if (f2 < f) { memcpy(v, v2, sizeof(Q) * NV); memcpy(r, r2, sizeof(Q) * m); f = f2; lam = fmaxq(lam / 10, 1e-34Q); improved = 1; break; }
            }
            lam *= 10;
        }
        if (!improved || f < 1e-31Q) break;
        if (getenv("NDEBUG_Q")) { char b[40]; quadmath_snprintf(b, sizeof b, "%.2Qe", f); fprintf(stderr, "    q it %d f %s lam %.1e\n", it, b, (double)lam); }
        if (it == ABANDON_IT && f > ABANDON_F) break;   /* not converging quadratically: a near-solution */
    }
    return f;
}

/* xorshift + Box-Muller */
static unsigned long long rs;
static double urand(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return ((rs >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static double nrand(void) { return sqrt(-2 * log(urand())) * cos(2 * M_PI * urand()); }
static int cmpd(const void *a, const void *b) { double x = *(double *)a, y = *(double *)b; return (x > y) - (x < y); }


static void rand_alt(double *x, int d) {           /* random coefficients, binomial scale */
    for (int j = 0; j < d; j++) { double bin = 1; for (int i = 0; i < j; i++) bin = bin * (d - i) / (i + 1); x[j] = nrand() * bin * 0.5; }
}
static void random_start(double *v) {
    rand_alt(v, P.g1); rand_alt(v + P.g1, P.g2); rand_alt(v + P.g1 + P.g2, P.l);
    double c[MAXD]; c[0] = 1; int dc = 0;
    for (int i = 0; i < P.g3; i++) { double root = (double)P.OM + urand(); c[dc + 1] = 0;
        for (int a = dc + 1; a >= 1; a--) c[a] = c[a - 1] - root * c[a]; c[0] = -root * c[0]; dc++; }
    for (int i = 0; i < P.g3; i++) v[P.g1 + P.g2 + P.l + i] = c[i];
    int o = P.g1 + P.g2 + P.l + P.g3;
    v[o] = -1 + 0.3 * nrand();                          /* c */
    v[o + 1] = (urand() < 0.5 ? -2 : 2) + 0.3 * nrand(); /* kk */
}
int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: %s d msign e g1 g2 g3 seed [max_starts] [cand_tol]\n", argv[0]); return 1; }
    P.d = atoi(argv[1]); P.msign = atoi(argv[2]); P.e = atoi(argv[3]); P.g1 = atoi(argv[4]); P.g2 = atoi(argv[5]); P.g3 = atoi(argv[6]);
    rs = 0x9E3779B97F4A7C15ULL * (unsigned long long)(atoll(argv[7]) + 1);
    long long maxst = argc > 8 ? atoll(argv[8]) : (long long)4e18;
    double ctol = argc > 9 ? atof(argv[9]) : 1e-9;
    P.k = (P.d - 3) / 8; P.l = P.k - P.g1 - P.g2 - P.g3;
    if (P.e + P.g1 + 2 * P.g2 + 3 * P.g3 != P.k || P.l < 0) { fprintf(stderr, "bad splitting\n"); return 2; }
    NV = P.g1 + P.g2 + P.l + P.g3 + 2;
    if (getenv("QIT")) ABANDON_IT = atoi(getenv("QIT"));
    if (getenv("QF")) ABANDON_F = (Q)atof(getenv("QF"));
    long w0; switch (P.d) { case 19: w0 = -24; break; case 43: w0 = -240; break; case 67: w0 = -1320; break; case 163: w0 = -160080; break; default: return 2; }
    long m = (long)llround(sqrt((double)((3 - w0) / 3)));
    Q rho = sqrtq((Q)(-w0)); P.rho = rho; P.OM = (Q)w0 / (rho * rho); P.ETA0 = sqrtq(3.0Q) * (Q)m / rho;
    P.R3 = sqrtq(108.0Q) / (rho * rho * rho); P.F1 = 3.0Q / (rho * rho); P.F0 = 9.0Q / (rho * rho * rho * rho); P.F3 = 27.0Q / powq(rho, 6);
    printf("d=%d k=%d e=%d g=(%d,%d,%d) l=%d msign=%d unknowns=%d\n", P.d, P.k, P.e, P.g1, P.g2, P.g3, P.l, P.msign, NV); fflush(stdout);
    double v[MAXV], best = 1e300; long long ncand = 0; time_t t0 = time(NULL), last = t0;
    for (long long st = 0; st < maxst; st++) {
        random_start(v);
        double f = lm_gen(F_d, NV, v, 400);
        if (f < best) best = f;
        time_t now = time(NULL);
        if (now - last >= 60) { printf("  [%lds] starts %lld, best %.2e, candidates %lld\n", (long)(now - t0), st + 1, best, ncand); fflush(stdout); last = now; }
        if (!(f < ctol)) continue;
        ncand++;
        Q vq[MAXV]; for (int a = 0; a < NV; a++) vq[a] = v[a];
        Q fq = refine_q(vq, 40);
        char buf[64]; quadmath_snprintf(buf, sizeof buf, "%.3Qe", fq);
        printf("  cand start %lld: double %.2e -> quad %s  c=%.4f kk=%.4f\n", st, f, buf, (double)vq[NV - 2], (double)vq[NV - 1]); fflush(stdout);
        if (getenv("DUMP")) { FILE *fd = fopen(getenv("DUMP"), "a");
            if (fd) { fprintf(fd, "%lld %s", st, buf); for (int a = 0; a < NV; a++) { char b2[64]; quadmath_snprintf(b2, sizeof b2, "%.32Qe", vq[a]); fprintf(fd, " %s", b2); } fprintf(fd, "\n"); fclose(fd); } }
        if (fq < 1e-27Q) { printf("HIT start %lld\n", st); for (int a = 0; a < NV; a++) { quadmath_snprintf(buf, sizeof buf, "%.25Qe", vq[a]); printf("  v%d = %s\n", a, buf); } fflush(stdout); if (!getenv("CONTINUE")) return 0; }
    }
    printf("done; best %.2e, candidates %lld\n", best, ncand);
    return 0;
}
