/* norm163.c - multistart search for the pure-cube norm-form Hesse section at d = 8k+3
   (d = 19, 43, 67, 163; notes, Subsection subsec:normform and Remark rem:d163).

   Stage 1 (double): Levenberg-Marquardt from structured random starts, in scaled units s = sqrt|w0| sigma.
   Stage 2 (__float128, libquadmath): Gauss-Newton refinement of each candidate.  The spurious
   near-solutions have residual ~ e^{-pi sqrt d} (~1e-20 at d = 163) and stall there; a genuine
   solution reaches ~1e-30.  Hits are printed with the unscaled integer unknowns.

   Build: gcc -O2 -march=native -o norm163 norm163.c -lquadmath -lm
   Run:   ./norm163 d msign seed [max_starts] [cand_tol] [abandon_it] [abandon_f]   (e.g. ./norm163 163 -1 1 1e15 1e-9 4 1e-18)
   Speed (2 cores, this machine): d=67 hits in about 1 s (starts 92..1959 for seeds 1..4); d=163 about 58 starts/s per process.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <quadmath.h>
#include <time.h>

#define MAXD 128
#define MAXV 32
#define MAXR 256

typedef __float128 Q;
typedef __complex128 QC;

static struct {
    int d, k, g, n, msign;
    long double w0, m;
    Q rho, OM, ETA0, R3, F1, F0;
} P;

/* double instantiation */
#define REAL double
#define CPLX double complex
#define CREAL creal
#define CIMAG cimag
#define PMUL pmul_d
#define RESID resid_d
#include "norm_resid.h"
#undef REAL
#undef CPLX
#undef CREAL
#undef CIMAG
#undef PMUL
#undef RESID
/* quad instantiation */
#define REAL Q
#define CPLX QC
#define CREAL crealq
#define CIMAG cimagq
#define PMUL pmul_q
#define RESID resid_q
#include "norm_resid.h"

static int NV;   /* n + g */
static int ABANDON_IT = 1000; static Q ABANDON_F = 1e-18Q;

static int F_d(const double *v, double *r) { return resid_d(v, v + P.n, r); }
static int F_q(const Q *v, Q *r) { return resid_q(v, v + P.n, r); }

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
static double lm_d(double *v, int maxit) {
    double r[MAXR], r2[MAXR], J[MAXR * MAXV], A[MAXV * MAXV], gr[MAXV], v2[MAXV];
    int m = F_d(v, r); double f = norm_d(r, m), lam = 1e-3;
    for (int it = 0; it < maxit; it++) {
        for (int j = 0; j < NV; j++) {
            double h = 1e-7 * fmax(1.0, fabs(v[j])), s = v[j];
            v[j] = s + h; F_d(v, r2); v[j] = s;
            for (int i = 0; i < m; i++) J[i * NV + j] = (r2[i] - r[i]) / h;
        }
        for (int a = 0; a < NV; a++) {
            double s = 0; for (int i = 0; i < m; i++) s += J[i * NV + a] * r[i]; gr[a] = -s;
            for (int b = 0; b <= a; b++) { double t = 0; for (int i = 0; i < m; i++) t += J[i * NV + a] * J[i * NV + b]; A[a * NV + b] = A[b * NV + a] = t; }
        }
        int improved = 0;
        for (int tries = 0; tries < 12; tries++) {
            double M[MAXV * MAXV], dx[MAXV];
            memcpy(M, A, sizeof(double) * NV * NV); memcpy(dx, gr, sizeof(double) * NV);
            for (int a = 0; a < NV; a++) M[a * NV + a] += lam * (A[a * NV + a] + 1e-30);
            if (chol_solve(M, dx, NV)) {
                for (int a = 0; a < NV; a++) v2[a] = v[a] + dx[a];
                F_d(v2, r2); double f2 = norm_d(r2, m);
                if (f2 < f && isfinite(f2)) {
                    double rel = (f - f2) / f;
                    memcpy(v, v2, sizeof(double) * NV); memcpy(r, r2, sizeof(double) * m); f = f2;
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

static void random_start(double *v, int mode) {
    int n = P.n, g = P.g;
    if (mode == 0 || mode == 1) {
        /* B with imaginary, sign-alternating roots i*sig_j*y_j, 0 < y < 1 (scaled), increasing */
        double yv[MAXV];
        for (int j = 0; j < n; j++) {
            double u = urand();
            yv[j] = mode == 0 ? u : 1 - pow(u, 2.5);        /* mode 1: clustered near 1 */
        }
        qsort(yv, n, sizeof(double), cmpd);
        double complex c[MAXD]; c[0] = 1; int dc = 0;
        for (int j = 0; j < n; j++) {
            double sg = (j % 2 ? 1 : -1) * (-P.msign);   /* first sign = -msign */
            double complex root = I * sg * yv[j];
            c[dc + 1] = 0;
            for (int i = dc + 1; i >= 1; i--) c[i] = c[i - 1] - root * c[i];
            c[0] = -root * c[0]; dc++;
        }
        /* c is low->high monic of degree n; x_j = Re(c_j / i^{(n-j)%2}) */
        for (int j = 0; j < n; j++) { double complex t = c[j]; if ((n - j) % 2) t /= I; v[j] = creal(t); }
    } else {
        for (int j = 0; j < n; j++) {
            double bin = 1; for (int i = 0; i < j; i++) bin = bin * (n - i) / (i + 1);
            v[j] = nrand() * bin * 0.5;
        }
    }
    /* G(W) monic with real roots W = om + u, u in (0,1) (t = -|w0| u scaled) */
    double c[MAXD]; c[0] = 1; int dc = 0;
    for (int i = 0; i < g; i++) {
        double root = (double)P.OM + urand();
        c[dc + 1] = 0;
        for (int a = dc + 1; a >= 1; a--) c[a] = c[a - 1] - root * c[a];
        c[0] = -root * c[0]; dc++;
    }
    for (int i = 0; i < g; i++) v[n + i] = c[i];
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s d msign seed [max_starts] [cand_tol]\n", argv[0]); return 1; }
    P.d = atoi(argv[1]); P.msign = atoi(argv[2]); rs = 0x9E3779B97F4A7C15ULL * (unsigned long long)(atoll(argv[3]) + 1);
    long long maxst = argc > 4 ? atoll(argv[4]) : (long long)4e18;
    double ctol = argc > 5 ? atof(argv[5]) : 1e-9;
    if (argc > 6) ABANDON_IT = atoi(argv[6]);
    if (argc > 7) ABANDON_F = (Q)atof(argv[7]);
    P.k = (P.d - 3) / 8; P.g = (P.k - 2) / 3; P.n = P.k - P.g; NV = P.n + P.g;
    long w0; switch (P.d) { case 19: w0 = -24; break; case 43: w0 = -240; break; case 67: w0 = -1320; break; case 163: w0 = -160080; break; default: return 2; }
    long m2 = (3 - w0) / 3; long m = (long)llround(sqrt((double)m2));
    Q rho = sqrtq((Q)(-w0));
    P.rho = rho; P.OM = (Q)w0 / (rho * rho); P.ETA0 = sqrtq(3.0Q) * (Q)m / rho;
    P.R3 = sqrtq(108.0Q) / (rho * rho * rho); P.F1 = 3.0Q / (rho * rho); P.F0 = 9.0Q / (rho * rho * rho * rho);
    printf("d=%d k=%d n=%d g=%d msign=%d w0=%ld m=%ld unknowns=%d\n", P.d, P.k, P.n, P.g, P.msign, w0, m, NV);
    fflush(stdout);
    double v[MAXV], best = 1e300; long long ncand = 0;
    time_t t0 = time(NULL), last = t0;
    for (long long st = 0; st < maxst; st++) {
        int mode = st % 3;
        random_start(v, mode);
        double f = lm_d(v, 400);
        if (f < best) best = f;
        time_t now = time(NULL);
        if (now - last >= 60) { printf("  [%lds] starts %lld, best %.2e, candidates %lld\n", (long)(now - t0), st + 1, best, ncand); fflush(stdout); last = now; }
        if (!(f < ctol)) continue;
        ncand++;
        Q vq[MAXV]; for (int a = 0; a < NV; a++) vq[a] = v[a];
        Q fq = refine_q(vq, 40);
        char buf[64]; quadmath_snprintf(buf, sizeof buf, "%.3Qe", fq);
        printf("  cand start %lld mode %d: double %.2e -> quad %s\n", st, mode, f, buf); fflush(stdout);
        if (fq < 1e-27Q) {
            printf("HIT start %lld\n", st);
            /* unscaled: beta_j = x_j rho^{n-j} / sqrt3^{(n-j)%2};  g_i = y_i rho^{2(g-i)} */
            for (int j = 0; j < P.n; j++) {
                Q b = vq[j] * powq(rho, P.n - j); if ((P.n - j) % 2) b /= sqrtq(3.0Q);
                quadmath_snprintf(buf, sizeof buf, "%.30Qe", b); printf("  b%d = %s\n", j, buf);
            }
            for (int i = 0; i < P.g; i++) {
                Q gg = vq[P.n + i] * powq(rho, 2 * (P.g - i));
                quadmath_snprintf(buf, sizeof buf, "%.30Qe", gg); printf("  g%d = %s\n", i, buf);
            }
            fflush(stdout);
            return 0;
        }
    }
    printf("done; best %.2e, candidates %lld\n", best, ncand);
    return 0;
}
