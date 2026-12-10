/* Residual of the pure-cube norm form (notes, Prop. normform), in scaled units s = rho*sigma,
   rho = sqrt|w0|.  Included twice by norm163.c with REAL/CPLX = double or __float128.
   Unknowns: x[0..n-1] (B(sigma) = sigma^n + sum x_j i^{(n-j)%2} sigma^j), y[0..g-1] (G monic in W/rho^2).
   Equations:  Odd(Psi) = i sigma N,  Even(Psi)_j = 0 for j > 2k,  Even(Psi)_{2k} = sqrt108/rho^3,
               (D - W R1)_j = 0 for j >= 2k,   with
   Psi = kappa eta B^3, eta = sigma + i msign sqrt3 m/rho, kappa = -2 i msign,
   L = B B~, R1 = G L, D = c sigma^2 F G^3 (c = -1), F = W^2 + f1 W + f0, N = D - 3 W R1, W = om - sigma^2. */

static void PMUL(const CPLX *a, int da, const CPLX *b, int db, CPLX *c) {
    for (int i = 0; i <= da + db; i++) c[i] = 0;
    for (int i = 0; i <= da; i++) for (int j = 0; j <= db; j++) c[i + j] += a[i] * b[j];
}

static int RESID(const REAL *x, const REAL *y, REAL *out) {
    const int n = P.n, g = P.g, k = P.k;
    CPLX B[MAXD], Bt[MAXD], L[MAXD], Wp[3], G[MAXD], T[MAXD], T2[MAXD], G3[MAXD], F[MAXD], D[MAXD], R1[MAXD], N[MAXD];
    CPLX B2[MAXD], B3[MAXD], Psi[MAXD], E[MAXD];
    const CPLX II = (CPLX)(1.0i);
    for (int j = 0; j < n; j++) { CPLX c = x[j]; if ((n - j) % 2) c *= II; B[j] = c; }
    B[n] = 1;
    for (int j = 0; j <= n; j++) Bt[j] = (j % 2) ? -B[j] : B[j];
    PMUL(B, n, Bt, n, L);                                   /* deg 2n */
    Wp[0] = (REAL)P.OM; Wp[1] = 0; Wp[2] = -1;              /* W = om - sigma^2 */
    /* G(W) by Horner in polynomials of sigma */
    int dG = 0; G[0] = 1;
    for (int i = g - 1; i >= 0; i--) {
        PMUL(G, dG, Wp, 2, T); dG += 2;
        for (int j = 0; j <= dG; j++) G[j] = T[j];
        G[0] += y[i];
    }
    PMUL(G, dG, G, dG, T); PMUL(T, 2 * dG, G, dG, G3);      /* deg 3dG */
    /* F = W^2 + f1 W + f0 */
    PMUL(Wp, 2, Wp, 2, F); F[0] += (REAL)P.F1 * Wp[0] + (REAL)P.F0; F[2] += (REAL)P.F1 * Wp[2];
    /* D = - sigma^2 F G^3 */
    PMUL(F, 4, G3, 3 * dG, T); int dD = 4 + 3 * dG + 2;
    D[0] = 0; D[1] = 0; for (int j = 2; j <= dD; j++) D[j] = -T[j - 2];
    PMUL(G, dG, L, 2 * n, R1); int dR = dG + 2 * n;
    PMUL(Wp, 2, R1, dR, T2); int dWR = dR + 2;              /* W R1 */
    int dN = dD > dWR ? dD : dWR;
    for (int j = 0; j <= dN; j++) {
        CPLX a = j <= dD ? D[j] : 0, b = j <= dWR ? T2[j] : 0;
        N[j] = a - 3 * b; E[j] = a - b;
    }
    PMUL(B, n, B, n, B2); PMUL(B2, 2 * n, B, n, B3);
    CPLX eta[2]; eta[0] = (REAL)P.msign * (REAL)P.ETA0 * II; eta[1] = 1;
    PMUL(eta, 1, B3, 3 * n, Psi); int dP = 3 * n + 1;
    CPLX kap = -2 * (REAL)P.msign * II;
    for (int j = 0; j <= dP; j++) Psi[j] *= kap;
    int m = 0;
    int top = dP > dN + 1 ? dP : dN + 1;
    for (int j = 1; j <= top; j += 2) {                     /* odd part */
        CPLX a = j <= dP ? Psi[j] : 0, b = (j - 1) <= dN ? N[j - 1] : 0;
        CPLX r = a - II * b; out[m++] = CREAL(r); out[m++] = CIMAG(r);
    }
    for (int j = 2 * k; j <= dP; j += 2) {                  /* top even part */
        CPLX r = Psi[j]; if (j == 2 * k) r -= (REAL)P.R3;
        out[m++] = CREAL(r); out[m++] = CIMAG(r);
    }
    for (int j = 2 * k; j <= dN; j += 2) { out[m++] = CREAL(E[j]); out[m++] = CIMAG(E[j]); }
    return m;
}
