/* General-splitting norm-form residual (scaled units), included twice by norm_mixed.c.
   D = c sigma^2 F_e G1 G2^2 G3^3,  R1 = G1 G2 G3 L,  Psi = i kk eta A1^2 A2 B^3,
   G1 = A1 A1~, G2 = A2 A2~, L = B B~ (alternating polys in sigma), G3 monic in W = om - sigma^2.
   e = 2: F = W^2 + f1 W + f0, eta = sigma + i msign sqrt3 m/rho;  e = 3: F = W^3 - f3, eta = 1.
   Unknowns v = [A1 (g1), A2 (g2), B (l), G3 (g3), c, kk]. */
static int ALT(const REAL *x, int d, CPLX *out) {
    const CPLX II = (CPLX)(1.0i);
    for (int j = 0; j < d; j++) { CPLX c = x[j]; if ((d - j) % 2) c *= II; out[j] = c; }
    out[d] = 1; return d;
}
static int RESID(const REAL *v, REAL *out) {
    const int g1 = P.g1, g2 = P.g2, g3 = P.g3, l = P.l, k = P.k, e = P.e;
    const CPLX II = (CPLX)(1.0i);
    CPLX A1[MAXD], A1t[MAXD], A2[MAXD], A2t[MAXD], B[MAXD], Bt[MAXD], G1[MAXD], G2[MAXD], L[MAXD], Wp[3], G3[MAXD], T[MAXD], T2[MAXD];
    CPLX F[MAXD], D[MAXD], R1[MAXD], N[MAXD], E[MAXD], Psi[MAXD], X[MAXD];
    ALT(v, g1, A1); ALT(v + g1, g2, A2); ALT(v + g1 + g2, l, B);
    for (int j = 0; j <= g1; j++) A1t[j] = (j % 2) ? -A1[j] : A1[j];
    for (int j = 0; j <= g2; j++) A2t[j] = (j % 2) ? -A2[j] : A2[j];
    for (int j = 0; j <= l; j++) Bt[j] = (j % 2) ? -B[j] : B[j];
    PMUL(A1, g1, A1t, g1, G1); PMUL(A2, g2, A2t, g2, G2); PMUL(B, l, Bt, l, L);
    Wp[0] = (REAL)P.OM; Wp[1] = 0; Wp[2] = -1;
    const REAL *y = v + g1 + g2 + l;
    int dG = 0; G3[0] = 1;
    for (int i = g3 - 1; i >= 0; i--) { PMUL(G3, dG, Wp, 2, T); dG += 2; for (int j = 0; j <= dG; j++) G3[j] = T[j]; G3[0] += y[i]; }
    REAL c = v[g1 + g2 + l + g3], kk = v[g1 + g2 + l + g3 + 1];
    int dF;
    if (e == 2) { PMUL(Wp, 2, Wp, 2, F); F[0] += (REAL)P.F1 * Wp[0] + (REAL)P.F0; F[2] += (REAL)P.F1 * Wp[2]; dF = 4; }
    else { PMUL(Wp, 2, Wp, 2, T); PMUL(T, 4, Wp, 2, F); F[0] -= (REAL)P.F3; dF = 6; }
    /* X = F G1 G2^2 G3^3 */
    int dX = dF; for (int j = 0; j <= dF; j++) X[j] = F[j];
    PMUL(X, dX, G1, 2 * g1, T); dX += 2 * g1; for (int j = 0; j <= dX; j++) X[j] = T[j];
    for (int r = 0; r < 2; r++) { PMUL(X, dX, G2, 2 * g2, T); dX += 2 * g2; for (int j = 0; j <= dX; j++) X[j] = T[j]; }
    for (int r = 0; r < 3; r++) { PMUL(X, dX, G3, dG, T); dX += dG; for (int j = 0; j <= dX; j++) X[j] = T[j]; }
    int dD = dX + 2; D[0] = 0; D[1] = 0; for (int j = 0; j <= dX; j++) D[j + 2] = c * X[j];
    /* R1 = G1 G2 G3 L */
    PMUL(G1, 2 * g1, G2, 2 * g2, T); int dR = 2 * g1 + 2 * g2;
    PMUL(T, dR, G3, dG, T2); dR += dG; PMUL(T2, dR, L, 2 * l, R1); dR += 2 * l;
    PMUL(Wp, 2, R1, dR, T2); int dWR = dR + 2;
    int dN = dD > dWR ? dD : dWR;
    for (int j = 0; j <= dN; j++) { CPLX a = j <= dD ? D[j] : 0, b = j <= dWR ? T2[j] : 0; N[j] = a - 3 * b; E[j] = a - b; }
    /* Psi = i kk eta A1^2 A2 B^3 */
    CPLX eta[2]; int de;
    if (e == 2) { eta[0] = (REAL)P.msign * (REAL)P.ETA0 * II; eta[1] = 1; de = 1; } else { eta[0] = 1; de = 0; }
    int dP = de; for (int j = 0; j <= de; j++) X[j] = eta[j];
    for (int r = 0; r < 2; r++) { PMUL(X, dP, A1, g1, T); dP += g1; for (int j = 0; j <= dP; j++) X[j] = T[j]; }
    PMUL(X, dP, A2, g2, T); dP += g2; for (int j = 0; j <= dP; j++) X[j] = T[j];
    for (int r = 0; r < 3; r++) { PMUL(X, dP, B, l, T); dP += l; for (int j = 0; j <= dP; j++) X[j] = T[j]; }
    for (int j = 0; j <= dP; j++) Psi[j] = kk * II * X[j];
    int m = 0, top = dP > dN + 1 ? dP : dN + 1;
    for (int j = 1; j <= top; j += 2) { CPLX a = j <= dP ? Psi[j] : 0, b = (j - 1) <= dN ? N[j - 1] : 0; CPLX r = a - II * b; out[m++] = CREAL(r); out[m++] = CIMAG(r); }
    for (int j = 2 * k; j <= dP; j += 2) { CPLX r = Psi[j]; if (j == 2 * k) r -= (REAL)P.R3; out[m++] = CREAL(r); out[m++] = CIMAG(r); }
    for (int j = 2 * k; j <= dN; j += 2) { out[m++] = CREAL(E[j]); out[m++] = CIMAG(E[j]); }
    return m;
}
