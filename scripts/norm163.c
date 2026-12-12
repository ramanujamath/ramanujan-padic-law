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
static int FIXED[MAXV];   /* coordinates held at their start value (env FIXIDX) */
static int ABANDON_IT = 1000; static Q ABANDON_F = 1e-18Q;

static double G0TARGET = 0; static int HAVE_G0 = 0; static double RELCOEF = 0, RELW = 1; static int HAVE_BW3 = 0; static double BW3T = 0, BW3W = 1;   /* optional constraint G(w0) = target (env G0VAL, unscaled) */
static int F_d(const double *v, double *r) {
    int m = resid_d(v, v + P.n, r);
    if (HAVE_BW3) {                                  /* B(msign m sqrt(-3)) = target  (W = 3; d = 19, 43, 67) */
        double y = (double)P.ETA0;                   /* sigma* = i msign y */
        double complex sig = I * (double)P.msign * y, acc = 1;  /* Horner, monic */
        for (int j = P.n - 1; j >= 0; j--) { double complex c = v[j]; if ((P.n - j) % 2) c *= I; acc = acc * sig + c; }
        r[m++] = BW3W * (creal(acc) - BW3T); r[m++] = BW3W * cimag(acc);
    }
    if (RELCOEF != 0) {                              /* B(0) = 9 p G(w0)  (d = 19, 43, 67), scaled form */
        double om = (double)P.OM, val = 1, pw = 1;
        for (int i = 0; i < P.g; i++) pw *= om; val = pw;
        pw = 1; for (int i = 0; i < P.g; i++) { val += v[P.n + i] * pw; pw *= om; }
        double x0 = v[0]; if (P.n % 2) x0 /= sqrt(3.0);   /* unscaled beta_0 phase factor */
        r[m++] = RELW * (fabs(x0) - RELCOEF * fabs(val));
    }
    if (HAVE_G0) {                                   /* scaled: G(W = w0) = sum y_i om^i + om^g, om = -1 */
        double om = (double)P.OM, val = 1, pw = 1;
        for (int i = 0; i < P.g; i++) pw *= om; val = pw;
        pw = 1; for (int i = 0; i < P.g; i++) { val += v[P.n + i] * pw; pw *= om; }
        r[m++] = (val - G0TARGET);
    }
    return m;
}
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

/* ---- Reduced system (top-down elimination) ----
   For D = 3n, 3n-1, ..., 2n+1 the coefficient equation at degree D (odd D always; even D only if D >= 2k)
   is affine in b_{D-1-2n} once the higher b's and G are known.  Those b's are eliminated; the free
   unknowns are the other b's and all of G.  d = 43: 1 free, d = 67: 3 free, d = 163: 11 free. */
static int NFREE, FREEIDX[MAXV], DETIDX[MAXV], DETDEG[MAXV], NDET;

static void setup_reduced(void) {
    int n = P.n, k = P.k; NFREE = 0; NDET = 0;
    const char *plan = getenv("PLAN");     /* "D:idx,D:idx,..." from the symbolic analysis (top-down) */
    if (plan) {
        int isdet2[MAXV] = {0}; char *s0 = strdup(plan), *tok = strtok(s0, ",");
        while (tok) { int D, i; if (sscanf(tok, "%d:%d", &D, &i) == 2) { DETDEG[NDET] = D; DETIDX[NDET] = i; isdet2[i] = 1; NDET++; } tok = strtok(NULL, ","); }
        for (int j = 0; j < NV; j++) if (!isdet2[j]) FREEIDX[NFREE++] = j;
        return;
    }
    int isdet[MAXV] = {0};
    for (int D = 3 * n; D >= 2 * n + 1; D--) {
        int i = D - 1 - 2 * n;
        if ((D % 2) || D >= 2 * k) { isdet[i] = 1; DETIDX[NDET] = i; DETDEG[NDET] = D; NDET++; }
    }
    for (int j = 0; j < n; j++) if (!isdet[j]) FREEIDX[NFREE++] = j;
    for (int i = 0; i < P.g; i++) FREEIDX[NFREE++] = n + i;
}

/* coefficient residual at degree D for full vector v (double), given precomputed G-polys */
typedef struct { double complex Dp[MAXD], WG[MAXD]; int dDp, dWG; } GPre;

static void gpre(const double *y, GPre *gp) {
    int g = P.g; double complex Wp[3] = {(double)P.OM, 0, -1}, G[MAXD], T[MAXD], G3[MAXD], F[MAXD];
    int dG = 0; G[0] = 1;
    for (int i = g - 1; i >= 0; i--) { pmul_d(G, dG, Wp, 2, T); dG += 2; for (int j = 0; j <= dG; j++) G[j] = T[j]; G[0] += y[i]; }
    pmul_d(G, dG, G, dG, T); pmul_d(T, 2 * dG, G, dG, G3);
    pmul_d(Wp, 2, Wp, 2, F); F[0] += (double)P.F1 * Wp[0] + (double)P.F0; F[2] += (double)P.F1 * Wp[2];
    pmul_d(F, 4, G3, 3 * dG, T); gp->dDp = 4 + 3 * dG + 2;
    gp->Dp[0] = 0; gp->Dp[1] = 0; for (int j = 2; j <= gp->dDp; j++) gp->Dp[j] = -T[j - 2];
    pmul_d(Wp, 2, G, dG, gp->WG); gp->dWG = dG + 2;
}

static double complex coefD(const double complex *B, const GPre *gp, int D) {
    int n = P.n;
    double complex e0 = (double)P.msign * (double)P.ETA0 * I, kap = -2.0 * P.msign * I;
    double complex b3a = 0, b3b = 0;
    for (int a = 0; a <= n; a++) for (int b = 0; b <= n; b++) {
        int c1 = D - 1 - a - b, c2 = D - a - b;
        if (c1 >= 0 && c1 <= n) b3a += B[a] * B[b] * B[c1];
        if (c2 >= 0 && c2 <= n) b3b += B[a] * B[b] * B[c2];
    }
    double complex psi = kap * (b3a + e0 * b3b);
    if (D % 2 == 0) return psi - (D == 2 * P.k ? (double)P.R3 : 0.0);
    int mm = D - 1; double complex wgl = 0;
    for (int j = 0; j <= 2 * n; j++) {
        int t = mm - j; if (t < 0 || t > gp->dWG) continue;
        double complex Lj = 0;
        for (int a = 0; a <= n; a++) { int b = j - a; if (b < 0 || b > n) continue; Lj += B[a] * B[b] * ((b % 2) ? -1.0 : 1.0); }
        wgl += gp->WG[t] * Lj;
    }
    double complex dp = mm <= gp->dDp ? gp->Dp[mm] : 0;
    return psi - I * (dp - 3.0 * wgl);
}

/* free -> full vector (x[0..n-1], y[0..g-1]); returns 0 if a pivot vanishes */
static int complete(const double *fr, double *v) {
    int n = P.n;
    for (int a = 0; a < NV; a++) v[a] = 0;
    for (int a = 0; a < NFREE; a++) v[FREEIDX[a]] = fr[a];
    GPre gp; gpre(v + n, &gp);
    double complex B[MAXD];
    for (int j = 0; j < n; j++) { double complex c = v[j]; if ((n - j) % 2) c *= I; B[j] = c; }
    B[n] = 1;
    for (int t = 0; t < NDET; t++) {
        int i = DETIDX[t], D = DETDEG[t];
        double complex c0, c1;
        if (i >= n) {                               /* a coefficient of G */
            v[i] = 0; gpre(v + n, &gp); c0 = coefD(B, &gp, D);
            v[i] = 1; gpre(v + n, &gp); c1 = coefD(B, &gp, D);
            double complex sl = c1 - c0; double val;
            if (fabs(creal(sl)) >= fabs(cimag(sl))) { if (creal(sl) == 0) return 0; val = -creal(c0) / creal(sl); }
            else val = -cimag(c0) / cimag(sl);
            v[i] = val; gpre(v + n, &gp); continue;
        }
        double complex ph = ((n - i) % 2) ? I : 1.0;
        B[i] = 0; c0 = coefD(B, &gp, D);
        B[i] = ph; c1 = coefD(B, &gp, D);
        double complex sl = c1 - c0;
        if (getenv("CHECKVEC")) printf("   D=%d i=%d c0=%.4e%+.4ei sl=%.4e%+.4ei\n", D, i, creal(c0), cimag(c0), creal(sl), cimag(sl));
        double val;
        if (fabs(creal(sl)) >= fabs(cimag(sl))) { if (creal(sl) == 0) return 0; val = -creal(c0) / creal(sl); }
        else val = -cimag(c0) / cimag(sl);
        v[i] = val; B[i] = val * ph;
    }
    return 1;
}

static int F_red(const double *fr, double *r) {
    double v[MAXV];
    if (!complete(fr, v)) { for (int i = 0; i < 4; i++) r[i] = 1e10; return 4; }
    return F_d(v, r);
}

/* ---- Root parametrisation (ROOTPARAM=1): genuine sections at d = 19, 43, 67 have
   B(sigma) = prod (sigma - i s_j y_j), 0 < y_1 < ... < y_n < 1 with alternating signs s_1 = -msign,
   and G with real roots W in (om, 0).  Unconstrained parameters p -> (y, u):
   y_j = sum_{i<=j} e^{p_i} / sum_{i<=n} e^{p_i}   (strictly increasing, y_n < 1 via an extra weight e^{p_extra}),
   u_i = 1/(1+e^{-q_i}),  W_i = om*(1-u_i). */
static int NPR;   /* n + 1 + g */
static void roots_to_x(const double *p, double *v) {
    int n = P.n, g = P.g;
    double w[MAXV], tot = 0;
    for (int j = 0; j <= n; j++) { w[j] = exp(fmin(p[j], 50)); tot += w[j]; }
    double complex c[MAXD]; c[0] = 1; int dc = 0; double acc = 0;
    for (int j = 0; j < n; j++) {
        acc += w[j]; double y = acc / tot;
        double sg = (j % 2 ? -1 : 1) * (-P.msign);
        double complex root = I * sg * y;
        c[dc + 1] = 0; for (int i = dc + 1; i >= 1; i--) c[i] = c[i - 1] - root * c[i]; c[0] = -root * c[0]; dc++;
    }
    for (int j = 0; j < n; j++) { double complex t = c[j]; if ((n - j) % 2) t /= I; v[j] = creal(t); }
    double cg[MAXD]; cg[0] = 1; int dg = 0;
    for (int i = 0; i < g; i++) {
        double u = 1.0 / (1.0 + exp(-p[n + 1 + i])); double root = (double)P.OM * (1 - u);
        cg[dg + 1] = 0; for (int a = dg + 1; a >= 1; a--) cg[a] = cg[a - 1] - root * cg[a]; cg[0] = -root * cg[0]; dg++;
    }
    for (int i = 0; i < g; i++) v[n + i] = cg[i];
}
static int F_root(const double *p, double *r) { double v[MAXV]; roots_to_x(p, v); return F_d(v, r); }
/* ROOTPARAM=2: y_j = |sin p_j| (index-ordered sign pattern), G roots W_i = om * sin^2 q_i */
static void roots2_to_x(const double *p, double *v) {
    int n = P.n, g = P.g;
    double complex c[MAXD]; c[0] = 1; int dc = 0;
    for (int j = 0; j < n; j++) {
        double y = fabs(sin(p[j]));
        double sg = (j % 2 ? -1 : 1) * (-P.msign);
        double complex root = I * sg * y;
        c[dc + 1] = 0; for (int i = dc + 1; i >= 1; i--) c[i] = c[i - 1] - root * c[i]; c[0] = -root * c[0]; dc++;
    }
    for (int j = 0; j < n; j++) { double complex t = c[j]; if ((n - j) % 2) t /= I; v[j] = creal(t); }
    double cg[MAXD]; cg[0] = 1; int dg = 0;
    for (int i = 0; i < g; i++) {
        double sq = sin(p[n + i]); double root = (double)P.OM * sq * sq;
        cg[dg + 1] = 0; for (int a = dg + 1; a >= 1; a--) cg[a] = cg[a - 1] - root * cg[a]; cg[0] = -root * cg[0]; dg++;
    }
    for (int i = 0; i < g; i++) v[n + i] = cg[i];
}
static int F_root2(const double *p, double *r) { double v[MAXV]; roots2_to_x(p, v); return F_d(v, r); }

/* Durand-Kerner roots of a monic complex polynomial c[0..d-1] + x^d */
static void dk_roots(const double complex *c, int d, double complex *z) {
    for (int i = 0; i < d; i++) z[i] = cpow(0.4 + 0.9 * I, i) * 1.1;
    for (int it = 0; it < 500; it++) {
        double mx = 0;
        for (int i = 0; i < d; i++) {
            double complex f = 1; for (int j = d - 1; j >= 0; j--) f = f * z[i] + c[j];
            double complex den = 1; for (int j = 0; j < d; j++) if (j != i) den *= (z[i] - z[j]);
            double complex dz = f / den; z[i] -= dz; if (cabs(dz) > mx) mx = cabs(dz);
        }
        if (mx < 1e-13) break;
    }
}
/* genuine-shaped: B roots imaginary with |y| < 1, G roots real in (om, 0) (scaled) */
static int struct_ok(const double *v) {
    const double tol = 2e-2; int n = P.n, g = P.g;
    double complex c[MAXD], z[MAXD];
    for (int j = 0; j < n; j++) { double complex t = v[j]; if ((n - j) % 2) t *= I; c[j] = t; }
    dk_roots(c, n, z);
    for (int i = 0; i < n; i++) if (fabs(creal(z[i])) > tol || fabs(cimag(z[i])) > 1 + tol) return 0;
    /* strict alternation in order of |y|, first sign -msign (d = 19, 43, 67) */
    for (int i = 1; i < n; i++) { double complex t = z[i]; int j = i - 1;
        while (j >= 0 && fabs(cimag(z[j])) > fabs(cimag(t))) { z[j + 1] = z[j]; j--; } z[j + 1] = t; }
    for (int i = 0; i < n; i++) { double want = (i % 2 ? -1.0 : 1.0) * (-P.msign); if (cimag(z[i]) * want <= 0) return 0; }
    for (int i = 0; i < g; i++) c[i] = v[n + i];
    dk_roots(c, g, z);
    for (int i = 0; i < g; i++) if (fabs(cimag(z[i])) > tol || creal(z[i]) < (double)P.OM - tol || creal(z[i]) > tol) return 0;
    if (getenv("INTERLACE")) {
        /* interlacing (d = 43, 67): on the W-axis, W_B = om + y^2 (y = |Im| of B's roots) and the roots of G
           occur as  B B G B B G ... B B  (each root of G between consecutive pairs of B-points) */
        double wb[MAXD], wg[MAXD];
        double complex zb[MAXD]; dk_roots(c, 0, zb);   /* no-op placeholder */
        for (int j = 0; j < n; j++) { double complex t = v[j]; if ((n - j) % 2) t *= I; c[j] = t; }
        double complex zz[MAXD]; dk_roots(c, n, zz);
        for (int i = 0; i < n; i++) wb[i] = (double)P.OM + cimag(zz[i]) * cimag(zz[i]);
        for (int i = 0; i < g; i++) wg[i] = creal(z[i]);
        /* sort both ascending */
        for (int a = 1; a < n; a++) { double t = wb[a]; int b = a - 1; while (b >= 0 && wb[b] > t) { wb[b + 1] = wb[b]; b--; } wb[b + 1] = t; }
        for (int a = 1; a < g; a++) { double t = wg[a]; int b = a - 1; while (b >= 0 && wg[b] > t) { wg[b + 1] = wg[b]; b--; } wg[b + 1] = t; }
        if (n != 2 * g + 2) return 1;
        for (int i = 0; i < g; i++) if (!(wb[2 * i + 1] < wg[i] && wg[i] < wb[2 * i + 2])) return 0;
    }
    return 1;
}

/* Levenberg-Marquardt in double, forward-difference Jacobian */
static double lm_gen(int (*FF)(const double *, double *), int NVv, double *v, int maxit) {
    double r[MAXR], r2[MAXR], J[MAXR * MAXV], A[MAXV * MAXV], gr[MAXV], v2[MAXV];
    int m = FF(v, r); double f = norm_d(r, m), lam = 1e-3;
    for (int it = 0; it < maxit; it++) {
        for (int j = 0; j < NVv; j++) {
            if (NVv == NV && FIXED[j]) { for (int i = 0; i < m; i++) J[i * NVv + j] = 0; continue; }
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
            for (int a = 0; a < NVv; a++) if (NVv == NV && FIXED[a]) { for (int b = 0; b < NVv; b++) M[a * NVv + b] = M[b * NVv + a] = 0; M[a * NVv + a] = 1; dx[a] = 0; }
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

static double lm_d(double *v, int maxit) { return lm_gen(F_d, NV, v, maxit); }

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
        if (mode == 1 && getenv("SINSTART")) {            /* y_j ~ sin(pi j/(2n+2)), warped toward 1 (d=43, 67) */
            double pw = 0.55 + 0.5 * urand();
            for (int j = 0; j < n; j++) {
                double tj = (j + 1 + 0.35 * (2 * urand() - 1)) / (n + 1.0);
                if (tj < 0.01) tj = 0.01; if (tj > 0.999) tj = 0.999;
                yv[j] = sin(M_PI / 2 * pow(tj, pw));
            }
        }
        qsort(yv, n, sizeof(double), cmpd);
        double complex c[MAXD]; c[0] = 1; int dc = 0;
        for (int j = 0; j < n; j++) {
            double sg = (j % 2 ? -1 : 1) * (-P.msign);   /* first sign = -msign */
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
            v[j] = nrand() * bin * (getenv("M2SCALE") ? atof(getenv("M2SCALE")) : 0.5);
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
    P.k = (P.d - 3) / 8; if (getenv("KOVER")) P.k = atoi(getenv("KOVER"));   /* shape override: section of another degree at this CM point */
    P.g = (P.k - 2) / 3; P.n = P.k - P.g; NV = P.n + P.g;
    long w0; switch (P.d) { case 19: w0 = -24; break; case 43: w0 = -240; break; case 67: w0 = -1320; break; case 163: w0 = -160080; break; default: return 2; }
    long m2 = (3 - w0) / 3; long m = (long)llround(sqrt((double)m2));
    Q rho = sqrtq((Q)(-w0));
    P.rho = rho; P.OM = (Q)w0 / (rho * rho); P.ETA0 = sqrtq(3.0Q) * (Q)m / rho;
    P.R3 = sqrtq(108.0Q) / (rho * rho * rho); P.F1 = 3.0Q / (rho * rho); P.F0 = 9.0Q / (rho * rho * rho * rho);
    int RED = getenv("REDUCED") != NULL; setup_reduced();
    if (getenv("BW3")) {    /* unscaled value of B at s = msign m sqrt(-3) */
        HAVE_BW3 = 1; BW3T = atof(getenv("BW3")) / pow((double)rho, P.n);
        if (getenv("BW3W")) BW3W = atof(getenv("BW3W"));
        printf("constraint B(msign m sqrt-3) = %s (scaled %.6e)\n", getenv("BW3"), BW3T);
    }
    if (getenv("RELP")) {   /* B(0) = 9 p |G(w0)|: in scaled units x0 = 9 p rho^(2g-n) Gs */
        RELCOEF = 9.0 * atof(getenv("RELP")) * pow((double)rho, 2 * P.g - P.n);
        if (getenv("RELW")) RELW = atof(getenv("RELW"));
        printf("relation B(0) = 9 p G(w0): scaled coefficient %.6f\n", RELCOEF);
    }
    if (getenv("G0VAL")) { HAVE_G0 = 1; G0TARGET = atof(getenv("G0VAL")) / pow((double)rho, 2 * P.g); }
    if (getenv("FIXIDX")) { char *s0 = strdup(getenv("FIXIDX")), *tok = strtok(s0, ","); while (tok) { FIXED[atoi(tok)] = 1; tok = strtok(NULL, ","); } }
    printf("d=%d k=%d n=%d g=%d msign=%d w0=%ld m=%ld unknowns=%d reduced=%d free=%d\n", P.d, P.k, P.n, P.g, P.msign, w0, m, NV, RED, NFREE);
    fflush(stdout);
    if (getenv("CHECKVEC")) {     /* unscaled beta_0..beta_{n-1}, g_0..g_{g-1}, comma separated */
        double v0[MAXV], v1[MAXV], fr[MAXV]; char *s0 = strdup(getenv("CHECKVEC")), *tok = strtok(s0, ",");
        for (int a = 0; a < NV && tok; a++, tok = strtok(NULL, ",")) {
            double val = atof(tok);
            if (a < P.n) { int e = P.n - a; val = val / pow((double)rho, e) * (e % 2 ? sqrt(3.0) : 1.0); }
            else { int i = a - P.n; val = val / pow((double)rho, 2 * (P.g - i)); }
            v0[a] = val;
        }
        double rr[MAXR]; int mm = F_d(v0, rr); printf("full residual at known solution: %.3e\n", norm_d(rr, mm));
        for (int a = 0; a < NFREE; a++) fr[a] = v0[FREEIDX[a]];
        complete(fr, v1);
        for (int a = 0; a < NV; a++) printf("  v[%d] known %.12e completed %.12e\n", a, v0[a], v1[a]);
        mm = F_d(v1, rr); printf("residual after completion: %.3e\n", norm_d(rr, mm));
        for (int t = 0; t < NDET; t++) printf("  det b%d at D=%d\n", DETIDX[t], DETDEG[t]);
        { GPre gp; gpre(v0 + P.n, &gp); double complex B[MAXD];
          for (int j = 0; j < P.n; j++) { double complex c = v0[j]; if ((P.n - j) % 2) c *= I; B[j] = c; } B[P.n] = 1;
          for (int D = 2 * P.k; D <= 3 * P.n + 1; D++) { double complex c = coefD(B, &gp, D); printf("  coefD(%d) at known = %.3e %+.3ei\n", D, creal(c), cimag(c)); }
          mm = F_d(v0, rr); for (int i = 0; i < mm; i++) printf("%.1e ", rr[i]); printf("\n"); }
        return 0;
    }
    double v[MAXV], best = 1e300; long long ncand = 0;
    time_t t0 = time(NULL), last = t0;
    for (long long st = 0; st < maxst; st++) {
        int mode = getenv("ONLYMODE") ? atoi(getenv("ONLYMODE")) : (int)(st % 3);
        random_start(v, mode);
        if (getenv("ROOTPARAM") && atoi(getenv("ROOTPARAM")) == 2) {
            /* hybrid: sin-pattern start in angles, short LM in root space, then coefficient LM */
            double pr[MAXV]; double pw = 0.55 + 0.5 * urand();
            for (int j = 0; j < P.n; j++) {
                double tj = (j + 1 + 0.35 * (2 * urand() - 1)) / (P.n + 1.0);
                if (tj < 0.01) tj = 0.01; if (tj > 0.999) tj = 0.999;
                pr[j] = M_PI / 2 * pow(tj, pw);
            }
            for (int i = 0; i < P.g; i++) pr[P.n + i] = asin(sqrt(urand()));
            lm_gen(F_root2, P.n + P.g, pr, atoi(getenv("RITER") ? getenv("RITER") : "60"));
            roots2_to_x(pr, v);
        } else if (getenv("ROOTPARAM")) {
            NPR = P.n + 1 + P.g; double pr[MAXV];
            for (int a = 0; a < NPR; a++) pr[a] = nrand() * (getenv("RPSCALE") ? atof(getenv("RPSCALE")) : 1.0);
            pr[P.n] -= 1.0 + 2 * urand();        /* weight of the gap y_n .. 1: small */
            double fr = lm_gen(F_root, NPR, pr, 600);
            roots_to_x(pr, v);
            double rr[MAXR]; int mm = F_d(v, rr); double f = norm_d(rr, mm);
            if (f < best) best = f;
            time_t now = time(NULL);
            if (now - last >= 60) { printf("  [%lds] starts %lld, best %.2e, candidates %lld\n", (long)(now - t0), st + 1, best, ncand); fflush(stdout); last = now; }
            (void)fr;
            if (!(f < ctol)) continue;
            /* polish in coefficient space (structure kept approximately), then the usual candidate path */
            f = lm_d(v, 200);
            goto candidate;
        }
        if (getenv("TRUEV")) {          /* testing: overwrite part of the start with true (unscaled) values */
            static double tv[MAXV]; static int init = 0;
            if (!init) { char *s0 = strdup(getenv("TRUEV")), *tok = strtok(s0, ",");
                for (int a = 0; a < NV && tok; a++, tok = strtok(NULL, ",")) { double val = atof(tok);
                    if (a < P.n) { int e = P.n - a; val = val / pow((double)P.rho, e) * (e % 2 ? sqrt(3.0) : 1.0); }
                    else { int i = a - P.n; val = val / pow((double)P.rho, 2 * (P.g - i)); }
                    tv[a] = val; } init = 1; }
            const char *which = getenv("TRUEPART");   /* "G" or "B" */
            for (int a = 0; a < NV; a++) if ((which[0] == 'G' && a >= P.n) || (which[0] == 'B' && a < P.n) || (which[0] == '0' && a == 0)) v[a] = tv[a];
        }
        double f;
        if (RED) {
            double fr[MAXV]; for (int a = 0; a < NFREE; a++) fr[a] = v[FREEIDX[a]];
            f = lm_gen(F_red, NFREE, fr, 400);
            if (!complete(fr, v)) continue;
            double rr[MAXR]; int mm = F_d(v, rr); f = norm_d(rr, mm);
        } else f = lm_d(v, 400);
        if (f < best) best = f;
        time_t now = time(NULL);
        if (now - last >= 60) { printf("  [%lds] starts %lld, best %.2e, candidates %lld\n", (long)(now - t0), st + 1, best, ncand); fflush(stdout); last = now; }
        if (!(f < ctol)) continue;
        candidate:
        if (getenv("STRUCTC") && !struct_ok(v)) continue;
        ncand++;
        Q vq[MAXV]; for (int a = 0; a < NV; a++) vq[a] = v[a];
        Q fq = refine_q(vq, 40);
        char buf[64]; quadmath_snprintf(buf, sizeof buf, "%.3Qe", fq);
        printf("  cand start %lld mode %d: double %.2e -> quad %s\n", st, mode, f, buf); fflush(stdout);
        if (getenv("DUMP") && fq < (Q)atof(getenv("DUMPTOL") ? getenv("DUMPTOL") : "1e-12")) {
            FILE *fd = fopen(getenv("DUMP"), "a");
            if (fd) { fprintf(fd, "%lld %s", st, buf);
                for (int a = 0; a < NV; a++) { char b2[64]; quadmath_snprintf(b2, sizeof b2, "%.32Qe", vq[a]); fprintf(fd, " %s", b2); }
                fprintf(fd, "\n"); fclose(fd); }
        }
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
