/*
 * hesse_homotopy.c -- all isolated solutions of the Hesse-section system (notes, Subsection 14.6).
 *
 * Unknowns: P(s) = E(t) + s M(t)  (t = s^2, deg_s P = n),  R(W) = W^m + r_{m-1} W^{m-1} + ... + r_0,
 * W = w0 - t.  Equations: every t-coefficient of
 *
 *        F = 2 E^3 + 6 t E M^2 + W R (E^2 - t M^2) - R^3 .
 *
 * The system is overdetermined.  We take N random complex combinations of the equations (N = number of
 * unknowns), solve that square system by a total-degree homotopy with the gamma trick (3^N paths, start
 * system x_i^3 = 1), and keep an endpoint only if Gauss-Newton on the FULL system converges there.
 * Every isolated solution of the full system is an isolated solution of the square one, so the method
 * finds all of them (with probability 1).
 *
 * Unknowns and equations are rescaled by powers of |w0| (E ~ |w0|^(m+1), R ~ |w0|^m, t ~ |w0|), so that
 * large CM points (d = 43, 67, 163) stay well conditioned.
 *
 * Usage:  hesse_homotopy n m w0 [first_path] [last_path] [seed] [s|-] [mincond]
 *   s        impose e_0 = r_0 = 0 (P and R share the factor s, as at d = 11, 19): two fewer unknowns
 *   mincond  reject endpoints where the full Jacobian is singular (pivot ratio of J^H J, default 1e-14)
 * Output (stdout): one line per accepted endpoint:
 *   SOL  resid  |R(w0)|  cond  then all unknowns as re im pairs (order e_0.., o_0.., r_0..r_{m-1}).
 * Build: gcc -O2 -march=native -o hesse_homotopy hesse_homotopy.c -lm
 * (gcc 13 with -O3 -march=native miscompiles the path tracker here: every path fails; -O2 and -O3 are fine.)
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef double complex cplx;
#define MAXD 128
#define MAXN 40

static int n, m, NE, NO, N, Q;     /* sizes: E coeffs, M coeffs, free unknowns, equations */
static int Nf, sfac, freeidx[MAXN];  /* full unknown count; shared-factor mode; free -> full index */
static double w0;
static cplx Cmix[MAXN][MAXD];      /* random mixing matrix */
static cplx gam;                   /* gamma */

/* polynomial helpers (coefficients low -> high, fixed length MAXD) */
static void pmul(const cplx *a, int da, const cplx *b, int db, cplx *c) {
    for (int k = 0; k <= da + db; k++) c[k] = 0;
    for (int i = 0; i <= da; i++) if (a[i] != 0) for (int j = 0; j <= db; j++) c[i + j] += a[i] * b[j];
}

/* Evaluate all coefficients F_j (j = 0..Q-1) and Jacobian dF_j/dx_k. */
static void evalF_raw(const cplx *x, cplx *F, cplx J[][MAXN]) {
    cplx E[MAXD] = {0}, M[MAXD] = {0}, W[2] = {w0, -1}, R[MAXD] = {0}, Wp[MAXN][MAXN];
    int dE = NE - 1, dM = NO - 1;
    for (int i = 0; i < NE; i++) E[i] = x[i];
    for (int i = 0; i < NO; i++) M[i] = x[NE + i];
    /* powers of W */
    for (int k = 0; k <= m; k++) for (int i = 0; i <= m; i++) Wp[k][i] = 0;
    Wp[0][0] = 1;
    for (int k = 1; k <= m; k++) pmul(Wp[k - 1], k - 1, W, 1, Wp[k]);
    /* R = Bc + sum_k r_k B_k.  Normal mode: B_k = W^k, Bc = W^m.
       Shared-factor mode: R = (W - w0) R1 = -t R1, R1 = W^(m-1) + sum_{k<m-1} r'_k W^k. */
    static cplx Bk[MAXN][MAXN]; cplx Bc[MAXN] = {0};
    for (int k = 0; k <= m; k++) for (int i = 0; i <= m; i++) Bk[k][i] = 0;
    if (!sfac) {
        for (int k = 0; k < m; k++) for (int i = 0; i <= k; i++) Bk[k][i] = Wp[k][i];
        for (int i = 0; i <= m; i++) Bc[i] = Wp[m][i];
    } else {
        for (int k = 0; k < m - 1; k++) for (int i = 0; i <= k; i++) Bk[k][i + 1] = -Wp[k][i];
        for (int i = 0; i <= m - 1; i++) Bc[i + 1] = -Wp[m - 1][i];
    }
    for (int i = 0; i <= m; i++) R[i] = Bc[i];
    for (int k = 0; k < m; k++) for (int i = 0; i <= m; i++) R[i] += x[NE + NO + k] * Bk[k][i];
    int dR = m;
    cplx E2[MAXD], E3[MAXD], M2[MAXD], tM2[MAXD], EtM2[MAXD], G[MAXD], WR[MAXD], WRG[MAXD], R2[MAXD], R3[MAXD];
    pmul(E, dE, E, dE, E2); pmul(E2, 2 * dE, E, dE, E3);
    if (NO > 0) { pmul(M, dM, M, dM, M2); } else { memset(M2, 0, sizeof(M2)); dM = 0; }
    int dM2 = (NO > 0) ? 2 * dM : 0;
    memset(tM2, 0, sizeof(tM2));
    for (int i = 0; i <= dM2; i++) tM2[i + 1] = (NO > 0) ? M2[i] : 0;
    int dtM2 = dM2 + 1;
    pmul(E, dE, tM2, dtM2, EtM2);
    int dG = (2 * dE > dtM2) ? 2 * dE : dtM2;
    for (int i = 0; i <= dG; i++) G[i] = (i <= 2 * dE ? E2[i] : 0) - (i <= dtM2 ? tM2[i] : 0);
    pmul(W, 1, R, dR, WR);
    pmul(WR, dR + 1, G, dG, WRG);
    pmul(R, dR, R, dR, R2); pmul(R2, 2 * dR, R, dR, R3);
    for (int j = 0; j < Q; j++) {
        cplx v = 0;
        if (j <= 3 * dE) v += 2 * E3[j];
        if (j <= dE + dtM2) v += 6 * EtM2[j];
        if (j <= dR + 1 + dG) v += WRG[j];
        if (j <= 3 * dR) v -= R3[j];
        F[j] = v;
    }
    if (!J) return;
    /* derivatives */
    cplx tmp[MAXD], tmp2[MAXD], base[MAXD];
    /* dF/de_i = t^i * (6 E^2 + 6 t M^2 + 2 W R E) */
    {
        cplx WRE[MAXD]; pmul(WR, dR + 1, E, dE, WRE);
        int db = 2 * dE; if (dtM2 > db) db = dtM2; if (dR + 1 + dE > db) db = dR + 1 + dE;
        for (int i = 0; i <= db; i++)
            base[i] = (i <= 2 * dE ? 6 * E2[i] : 0) + (i <= dtM2 ? 6 * tM2[i] : 0) + (i <= dR + 1 + dE ? 2 * WRE[i] : 0);
        for (int k = 0; k < NE; k++)
            for (int j = 0; j < Q; j++) J[j][k] = (j - k >= 0 && j - k <= db) ? base[j - k] : 0;
    }
    /* dF/do_i = t^i * (12 t E M - 2 t W R M) */
    if (NO > 0) {
        cplx EM[MAXD], WRM[MAXD];
        pmul(E, dE, M, dM, EM); pmul(WR, dR + 1, M, dM, WRM);
        int db = 1 + ((dE + dM > dR + 1 + dM) ? dE + dM : dR + 1 + dM);
        memset(base, 0, sizeof(base));
        for (int i = 0; i <= dE + dM; i++) base[i + 1] += 12 * EM[i];
        for (int i = 0; i <= dR + 1 + dM; i++) base[i + 1] -= 2 * WRM[i];
        for (int k = 0; k < NO; k++)
            for (int j = 0; j < Q; j++) J[j][NE + k] = (j - k >= 0 && j - k <= db) ? base[j - k] : 0;
    }
    /* dF/dr_k = W^k * (W G - 3 R^2) */
    {
        cplx WG[MAXD]; pmul(W, 1, G, dG, WG);
        int db = (dG + 1 > 2 * dR) ? dG + 1 : 2 * dR;
        for (int i = 0; i <= db; i++) base[i] = (i <= dG + 1 ? WG[i] : 0) - (i <= 2 * dR ? 3 * R2[i] : 0);
        for (int k = 0; k < m; k++) {
            pmul(Bk[k], m, base, db, tmp);
            for (int j = 0; j < Q; j++) J[j][NE + NO + k] = (j <= m + db) ? tmp[j] : 0;
        }
    }
    (void)tmp2;
}

/* Scaling for large |w0| (heuristic weights, see the header): unknowns x = xh * scx, equations F / sce. */
static double scx[MAXN], sce[MAXD];
static void setup_scaling(void) {
    double L = fabs(w0) > 1 ? fabs(w0) : 1, a = m + 1;
    for (int i = 0; i < NE; i++) scx[i] = pow(L, a - i);
    for (int i = 0; i < NO; i++) scx[NE + i] = pow(L, a - 0.5 - i);
    for (int k = 0; k < m; k++) scx[NE + NO + k] = pow(L, (sfac ? m - 1 : m) - k);
    for (int j = 0; j < Q; j++) sce[j] = pow(L, 3 * a - j);
}
static void evalF(const cplx *xh, cplx *F, cplx J[][MAXN]) {
    cplx x[MAXN] = {0};
    static cplx Jf[MAXD][MAXN];
    for (int k = 0; k < N; k++) x[freeidx[k]] = xh[k] * scx[freeidx[k]];
    evalF_raw(x, F, J ? Jf : NULL);
    for (int j = 0; j < Q; j++) {
        F[j] /= sce[j];
        if (J) for (int k = 0; k < N; k++) J[j][k] = Jf[j][freeidx[k]] * scx[freeidx[k]] / sce[j];
    }
}

/* conditioning of the full system at x: ratio of smallest to largest LU pivot of J^H J (0 = singular) */
static double full_cond(const cplx *x) {
    static cplx F[MAXD], JF[MAXD][MAXN], a[MAXN][MAXN];
    evalF(x, F, JF);
    for (int i = 0; i < N; i++) for (int k = 0; k < N; k++) {
        cplx s = 0; for (int j = 0; j < Q; j++) s += conj(JF[j][i]) * JF[j][k]; a[i][k] = s;
    }
    double pmin = 1e300, pmax = 0;
    for (int c = 0; c < N; c++) {
        int p = c; double best = cabs(a[c][c]);
        for (int r = c + 1; r < N; r++) if (cabs(a[r][c]) > best) { best = cabs(a[r][c]); p = r; }
        if (p != c) for (int j = 0; j < N; j++) { cplx t = a[c][j]; a[c][j] = a[p][j]; a[p][j] = t; }
        if (best < pmin) pmin = best; if (best > pmax) pmax = best;
        if (best == 0) return 0;
        for (int r = c + 1; r < N; r++) { cplx f = a[r][c] / a[c][c]; for (int j = c; j < N; j++) a[r][j] -= f * a[c][j]; }
    }
    return pmax > 0 ? pmin / pmax : 0;
}

/* square target system G = C F, start S_i = x_i^3 - 1 ; H = (1-tau) gam S + tau G */
static void evalH(const cplx *x, double tau, cplx *H, cplx Hx[][MAXN], cplx *Ht) {
    static cplx F[MAXD], JF[MAXD][MAXN];
    evalF(x, F, JF);
    for (int i = 0; i < N; i++) {
        cplx g = 0;
        for (int j = 0; j < Q; j++) g += Cmix[i][j] * F[j];
        cplx s = x[i] * x[i] * x[i] - 1;
        H[i] = (1 - tau) * gam * s + tau * g;
        if (Ht) Ht[i] = g - gam * s;
        if (Hx) {
            for (int k = 0; k < N; k++) {
                cplx d = 0;
                for (int j = 0; j < Q; j++) d += Cmix[i][j] * JF[j][k];
                Hx[i][k] = tau * d;
            }
            Hx[i][i] += (1 - tau) * gam * 3 * x[i] * x[i];
        }
    }
}

/* solve A y = b (N x N) by Gaussian elimination with partial pivoting; returns 0 if singular */
static int lsolve(cplx A[][MAXN], cplx *b, cplx *y, int nn) {
    static cplx a[MAXN][MAXN + 1];
    for (int i = 0; i < nn; i++) { for (int j = 0; j < nn; j++) a[i][j] = A[i][j]; a[i][nn] = b[i]; }
    for (int c = 0; c < nn; c++) {
        int p = c; double best = cabs(a[c][c]);
        for (int r = c + 1; r < nn; r++) if (cabs(a[r][c]) > best) { best = cabs(a[r][c]); p = r; }
        if (best < 1e-300) return 0;
        if (p != c) for (int j = 0; j <= nn; j++) { cplx t = a[c][j]; a[c][j] = a[p][j]; a[p][j] = t; }
        for (int r = c + 1; r < nn; r++) {
            cplx f = a[r][c] / a[c][c];
            if (f != 0) for (int j = c; j <= nn; j++) a[r][j] -= f * a[c][j];
        }
    }
    for (int i = nn - 1; i >= 0; i--) {
        cplx s = a[i][nn];
        for (int j = i + 1; j < nn; j++) s -= a[i][j] * y[j];
        y[i] = s / a[i][i];
    }
    return 1;
}

static double vnorm(const cplx *v, int k) { double s = 0; for (int i = 0; i < k; i++) s += creal(v[i] * conj(v[i])); return sqrt(s); }

/* Gauss-Newton on the full overdetermined system via normal equations; returns final residual */
static double full_newton(cplx *x, int iters) {
    static cplx F[MAXD], JF[MAXD][MAXN], A[MAXN][MAXN], b[MAXN], dx[MAXN];
    for (int it = 0; it < iters; it++) {
        evalF(x, F, JF);
        for (int i = 0; i < N; i++) {
            b[i] = 0;
            for (int j = 0; j < Q; j++) b[i] -= conj(JF[j][i]) * F[j];
            for (int k = 0; k < N; k++) {
                cplx s = 0;
                for (int j = 0; j < Q; j++) s += conj(JF[j][i]) * JF[j][k];
                A[i][k] = s;
            }
        }
        if (!lsolve(A, b, dx, N)) break;
        for (int i = 0; i < N; i++) x[i] += dx[i];
        if (!isfinite(creal(x[0]))) return 1e300;
    }
    evalF(x, F, NULL);
    return vnorm(F, Q) / (1 + pow(vnorm(x, N), 3));
}

/* track one path; returns 1 if it reached tau ~ 1 */
static int track(cplx *x) {
    static cplx H[MAXN], Hx[MAXN][MAXN], Ht[MAXN], dx[MAXN], x0[MAXN], x1[MAXN], rhs[MAXN];
    double tau = 0, h = 0.01;
    int steps = 0;
    while (tau < 1 && steps < 20000) {
        steps++;
        if (tau + h > 1) h = 1 - tau;
        memcpy(x0, x, sizeof(cplx) * N);
        /* RK4 predictor of dx/dtau = -Hx^{-1} Ht */
        cplx k1[MAXN], k2[MAXN], k3[MAXN], k4[MAXN], xt[MAXN];
        int ok = 1;
        evalH(x, tau, H, Hx, Ht); for (int i = 0; i < N; i++) rhs[i] = -Ht[i]; ok &= lsolve(Hx, rhs, k1, N);
        for (int i = 0; i < N; i++) xt[i] = x[i] + 0.5 * h * k1[i];
        evalH(xt, tau + 0.5 * h, H, Hx, Ht); for (int i = 0; i < N; i++) rhs[i] = -Ht[i]; ok &= lsolve(Hx, rhs, k2, N);
        for (int i = 0; i < N; i++) xt[i] = x[i] + 0.5 * h * k2[i];
        evalH(xt, tau + 0.5 * h, H, Hx, Ht); for (int i = 0; i < N; i++) rhs[i] = -Ht[i]; ok &= lsolve(Hx, rhs, k3, N);
        for (int i = 0; i < N; i++) xt[i] = x[i] + h * k3[i];
        evalH(xt, tau + h, H, Hx, Ht); for (int i = 0; i < N; i++) rhs[i] = -Ht[i]; ok &= lsolve(Hx, rhs, k4, N);
        if (!ok) { h *= 0.5; if (h < 1e-14) return 0; continue; }
        for (int i = 0; i < N; i++) x1[i] = x[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        /* Newton corrector at tau + h */
        double scale = 1 + vnorm(x1, N), err = 0; int conv = 0;
        for (int it = 0; it < 4; it++) {
            evalH(x1, tau + h, H, Hx, NULL);
            if (!lsolve(Hx, H, dx, N)) break;
            for (int i = 0; i < N; i++) x1[i] -= dx[i];
            err = vnorm(dx, N) / scale;
            if (err < 1e-11) { conv = 1; break; }
        }
        if (conv) {
            memcpy(x, x1, sizeof(cplx) * N);
            tau += h;
            if (vnorm(x, N) > 1e7) return 0;               /* diverging to infinity */
            h = fmin(h * 1.6, 0.05);
        } else {
            memcpy(x, x0, sizeof(cplx) * N);
            h *= 0.5;
            if (h < 1e-13) return tau > 1 - 1e-6;          /* stalled near a singular endpoint */
        }
    }
    return tau >= 1;
}

static double urand(void) { return (rand() + 0.5) / ((double)RAND_MAX + 1); }
static cplx crandn(void) { double u = urand(), v = urand(); return sqrt(-2 * log(u)) * cexp(2 * M_PI * I * v); }

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s n m w0 [first] [last] [seed]\n", argv[0]); return 1; }
    n = atoi(argv[1]); m = atoi(argv[2]); w0 = atof(argv[3]);
    long first = argc > 4 ? atol(argv[4]) : 0, last = argc > 5 ? atol(argv[5]) : -1;
    unsigned seed = argc > 6 ? (unsigned)atol(argv[6]) : 12345u;
    sfac = argc > 7 && argv[7][0] == 's';
    NE = n / 2 + 1; NO = (n + 1) / 2; Nf = NE + NO + m;
    /* shared-factor mode: P(0) = 0 and R(W = w0) = 0, i.e. s | P and s^2 | R (as at d = 11, 19) */
    N = 0;
    for (int k = 0; k < Nf; k++) {
        if (sfac && (k == 0 || (m > 0 && k == NE + NO + m - 1))) continue;
        freeidx[N++] = k;
    }
    /* degree of F in t */
    int dE = NE - 1, dM = NO - 1;
    int d1 = 3 * dE, d2 = NO ? dE + 2 * dM + 1 : 0, d3 = m + 1 + (NO ? (2 * dE > 2 * dM + 1 ? 2 * dE : 2 * dM + 1) : 2 * dE), d4 = 3 * m;
    int dF = d1; if (d2 > dF) dF = d2; if (d3 > dF) dF = d3; if (d4 > dF) dF = d4;
    Q = dF + 1;
    if (N > MAXN || Q > MAXD) { fprintf(stderr, "too large\n"); return 1; }
    setup_scaling();
    srand(seed);
    gam = cexp(2 * M_PI * I * urand());
    for (int i = 0; i < N; i++) for (int j = 0; j < Q; j++) Cmix[i][j] = crandn();
    long total = 1; for (int i = 0; i < N; i++) total *= 3;
    double mincond = argc > 8 ? atof(argv[8]) : 1e-14;
    if (last < 0 || last > total) last = total;
    fprintf(stderr, "n=%d m=%d w0=%g: N=%d unknowns, Q=%d equations, %ld paths [%ld,%ld)\n", n, m, w0, N, Q, total, first, last);
    long reached = 0, accepted = 0;
    cplx x[MAXN];
    for (long p = first; p < last; p++) {
        long q = p;
        for (int i = 0; i < N; i++) { int r = q % 3; q /= 3; x[i] = cexp(2 * M_PI * I * r / 3.0); }
        if (!track(x)) continue;
        reached++;
        double res = full_newton(x, 30);
        if (!(res < 1e-11) || vnorm(x, N) > 1e6) continue;     /* reject points at (numerical) infinity */
        double cond = full_cond(x);
        if (cond < mincond) continue;                          /* singular: on a positive-dimensional component */
        cplx xf[MAXN] = {0};
        for (int i = 0; i < N; i++) xf[freeidx[i]] = x[i] * scx[freeidx[i]];   /* actual coefficients */
        if (sfac && m > 0) {                                   /* R = (W - w0) R1: back to the coefficients of R */
            cplx rp[MAXN], rr[MAXN];
            for (int k = 0; k < m - 1; k++) rp[k] = xf[NE + NO + k];
            rp[m - 1] = 1;
            for (int k = 0; k < m; k++) rr[k] = (k > 0 ? rp[k - 1] : 0) - w0 * rp[k];
            for (int k = 0; k < m; k++) xf[NE + NO + k] = rr[k];
        }
        cplx R0 = 1;                                           /* R(W) at W = w0, i.e. at s = 0: Horner */
        for (int k = m - 1; k >= 0; k--) R0 = R0 * w0 + xf[NE + NO + k];
        accepted++;
        printf("SOL %.3e %.6e %.3e", res, cabs(R0), cond);
        for (int i = 0; i < Nf; i++) printf(" %.17g %.17g", creal(xf[i]), cimag(xf[i]));
        printf("\n");
        fflush(stdout);
    }
    fprintf(stderr, "paths reached tau=1: %ld, accepted by full system: %ld\n", reached, accepted);
    return 0;
}
