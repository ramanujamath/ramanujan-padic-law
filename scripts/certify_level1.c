/* certify_level1.c -- independent certified check of the level-one numerical steps (Section 13), in C with
   FLINT 3 / Arb ball arithmetic. Covers the sections with rational data: |D| = 7, 11, 19, 43, 67, 163.
   (scripts/certify_level1.py covers all eleven; this program shares no code with it.)

   For each section: exact Hesse identity; certified isolation of all roots of P and R (arb_fmpz_poly_complex_roots,
   exact root s = 0 kept exact); enclosure of D(beta_S) by Prop. prop:l1:hessebeta at lambda = +-i sqrt(-4 w0);
   D_chi = (D(+) - D(-))/2; L(2, chi) from certified Hurwitz zeta values; R(h1)(tau0) with exact h_n and a rigorous
   tail bound (majorant of Lemma lem:l1:nonvan). Certifies
     (A) r_D = |D_chi|/(sqrt|D_chi| L(2,chi)) = a/b: a/b in the enclosure and diameter < 1/(b M);
     (B) |D_chi|/(y0 R(h1)(tau0)) in (20, 60);   (C) R(h1)(tau0) > 0.
   Build: gcc -O2 -o certify_level1 certify_level1.c -lflint -lmpfr -lgmp -lm
   Usage: ./certify_level1 [prec_bits]      (run from scripts/; reads ../data/level1_section_d{43,67,163}.json) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_fmpz_poly.h>

static slong PREC = 640;

/* ---------- input ---------- */
static void poly_from_si(fmpz_poly_t p, const slong *c, slong n) {
    fmpz_poly_zero(p);
    for (slong i = 0; i < n; i++) fmpz_poly_set_coeff_si(p, i, c[i]);
}

/* read the array "key": ["..", ".."] of decimal integers from a JSON file */
static int poly_from_json(fmpz_poly_t p, const char *file, const char *key) {
    FILE *f = fopen(file, "r"); if (!f) { fprintf(stderr, "cannot open %s\n", file); return 0; }
    fseek(f, 0, SEEK_END); long n = ftell(f); fseek(f, 0, SEEK_SET);
    char *buf = malloc(n + 1); if (fread(buf, 1, n, f) != (size_t) n) { fclose(f); free(buf); return 0; }
    buf[n] = 0; fclose(f);
    char pat[32]; snprintf(pat, sizeof pat, "\"%s\"", key);
    char *q = strstr(buf, pat); if (!q) { free(buf); return 0; }
    q = strchr(q, '['); char *end = strchr(q, ']');
    fmpz_poly_zero(p); slong i = 0; fmpz_t c; fmpz_init(c);
    for (char *r = q; r < end; ) {
        char *a = strchr(r, '"'); if (!a || a > end) break;
        char *b = strchr(a + 1, '"'); *b = 0;
        if (fmpz_set_str(c, a + 1, 10)) { fprintf(stderr, "bad integer in %s\n", file); exit(1); }
        fmpz_poly_set_coeff_fmpz(p, i++, c); r = b + 1;
    }
    fmpz_clear(c); free(buf); return 1;
}

/* ---------- exact Hesse identity P^3 + P~^3 + (w0 - s^2) R P P~ = R^3 ---------- */
static int hesse_ok(const fmpz_poly_t P, const fmpz_poly_t R, slong w0n, slong w0d) {
    fmpq_poly_t p, pt, r, w, lhs, t;
    fmpq_poly_init(p); fmpq_poly_init(pt); fmpq_poly_init(r); fmpq_poly_init(w); fmpq_poly_init(lhs); fmpq_poly_init(t);
    fmpq_poly_set_fmpz_poly(p, P); fmpq_poly_set_fmpz_poly(r, R);
    fmpq_poly_set(pt, p);
    for (slong i = 1; i <= fmpq_poly_degree(pt); i += 2) { fmpq_t c; fmpq_init(c); fmpq_poly_get_coeff_fmpq(c, pt, i); fmpq_neg(c, c); fmpq_poly_set_coeff_fmpq(pt, i, c); fmpq_clear(c); }
    fmpq_t c; fmpq_init(c); fmpq_set_si(c, w0n, w0d); fmpq_poly_set_coeff_fmpq(w, 0, c); fmpq_poly_set_coeff_si(w, 2, -1); fmpq_clear(c);
    fmpq_poly_pow(lhs, p, 3); fmpq_poly_pow(t, pt, 3); fmpq_poly_add(lhs, lhs, t);
    fmpq_poly_mul(t, w, r); fmpq_poly_mul(t, t, p); fmpq_poly_mul(t, t, pt); fmpq_poly_add(lhs, lhs, t);
    fmpq_poly_pow(t, r, 3); fmpq_poly_sub(lhs, lhs, t);
    int ok = fmpq_poly_is_zero(lhs);
    fmpq_poly_clear(p); fmpq_poly_clear(pt); fmpq_poly_clear(r); fmpq_poly_clear(w); fmpq_poly_clear(lhs); fmpq_poly_clear(t);
    return ok;
}

/* ---------- roots: s^k * rest, rest squarefree, all roots of rest isolated ---------- */
typedef struct { slong k, n; acb_ptr z; } roots_t;
static void get_roots(roots_t *rt, const fmpz_poly_t P) {
    slong k = 0; while (fmpz_is_zero(P->coeffs + k)) k++;
    fmpz_poly_t q, dq, g; fmpz_poly_init(q); fmpz_poly_init(dq); fmpz_poly_init(g);
    fmpz_poly_shift_right(q, P, k);
    fmpz_poly_derivative(dq, q); fmpz_poly_gcd(g, q, dq);
    if (fmpz_poly_degree(q) > 0 && fmpz_poly_degree(g) != 0) { fprintf(stderr, "polynomial not squarefree away from 0\n"); exit(1); }
    rt->k = k; rt->n = fmpz_poly_degree(q); rt->z = _acb_vec_init(rt->n > 0 ? rt->n : 1);
    if (rt->n > 0) arb_fmpz_poly_complex_roots(rt->z, q, 0, PREC);
    fmpz_poly_clear(q); fmpz_poly_clear(dq); fmpz_poly_clear(g);
}

/* ---------- Bloch-Wigner D(x), using the six-fold symmetry to stay away from branch cuts ---------- */
static int bw(arb_t out, const acb_t x) {
    acb_t c[6], one, t; int sg[6] = {1, 1, 1, -1, -1, -1};
    for (int i = 0; i < 6; i++) acb_init(c[i]);
    acb_init(one); acb_init(t); acb_one(one);
    acb_set(c[0], x);                                         /* x            */
    acb_inv(t, x, PREC); acb_sub(c[1], one, t, PREC);               /* 1 - 1/x      */
    acb_sub(t, one, x, PREC); acb_inv(c[2], t, PREC);         /* 1/(1-x)      */
    acb_inv(c[3], x, PREC);                                   /* 1/x   (-)    */
    acb_sub(c[4], one, x, PREC);                              /* 1 - x (-)    */
    acb_sub(t, x, one, PREC); acb_div(c[5], x, t, PREC);      /* x/(x-1) (-)  */
    int pick = -1;
    for (int i = 0; i < 6 && pick < 0; i++) {
        if (!acb_is_finite(c[i])) continue;
        double re = arf_get_d(arb_midref(acb_realref(c[i])), ARF_RND_NEAR), im = arf_get_d(arb_midref(acb_imagref(c[i])), ARF_RND_NEAR);
        if (re * re + im * im <= 1.0002 && re <= 0.5001) pick = i;
    }
    int ok = 0;
    if (pick >= 0) {
        acb_t y, s2, li, omy; arb_t ay, ar, lg;
        acb_init(y); acb_init(s2); acb_init(li); acb_init(omy); arb_init(ay); arb_init(ar); arb_init(lg);
        acb_set(y, c[pick]); acb_set_si(s2, 2);
        acb_abs(ay, y, PREC); acb_sub(omy, one, y, PREC);
        if (arb_is_positive(ay) && arb_is_positive(acb_realref(omy))) {
            acb_polylog(li, s2, y, PREC); acb_arg(ar, omy, PREC); arb_log(lg, ay, PREC);
            arb_mul(out, ar, lg, PREC); arb_add(out, out, acb_imagref(li), PREC);
            if (sg[pick] < 0) arb_neg(out, out);
            ok = arb_is_finite(out);
        }
        acb_clear(y); acb_clear(s2); acb_clear(li); acb_clear(omy); arb_clear(ay); arb_clear(ar); arb_clear(lg);
    }
    for (int i = 0; i < 6; i++) acb_clear(c[i]);
    acb_clear(one); acb_clear(t);
    if (!ok) { fprintf(stderr, "Bloch-Wigner evaluation failed\n"); exit(1); }
    return ok;
}

static void eval_poly(acb_t v, const fmpz_poly_t P, const acb_t x) {
    acb_zero(v);
    for (slong i = fmpz_poly_degree(P); i >= 0; i--) { acb_mul(v, v, x, PREC); acb_add_fmpz(v, v, P->coeffs + i, PREC); }
}

/* D(beta_S) at lambda (Prop. prop:l1:hessebeta; zero arguments from the exact root s = 0 dropped) */
static void D_beta(arb_t out, const fmpz_poly_t P, const fmpz_poly_t R, const roots_t *rp, const roots_t *rr, const acb_t lam) {
    acb_t half, mh, pv, rv, pi0, num, den, arg; arb_t S1, S2, S3, b;
    acb_init(half); acb_init(mh); acb_init(pv); acb_init(rv); acb_init(pi0); acb_init(num); acb_init(den); acb_init(arg);
    arb_init(S1); arb_init(S2); arb_init(S3); arb_init(b);
    acb_mul_2exp_si(half, lam, -1); acb_neg(mh, half);
    eval_poly(pv, P, mh); eval_poly(rv, R, mh); acb_div(pi0, pv, rv, PREC); acb_pow_ui(pi0, pi0, 3, PREC);
    slong nP = rp->k + rp->n, nR = rr->k + rr->n;
    acb_t zero; acb_init(zero);
#define ROOT(rt, i) ((i) < (rt)->k ? zero : (rt)->z + ((i) - (rt)->k))
#define ISZ(rt, i) ((i) < (rt)->k)
    for (slong i = 0; i < nP; i++) {
        acb_add(den, ROOT(rp, i), half, PREC);                     /* p_i = s_i + lam/2 */
        for (slong j = 0; j < nP; j++) {                           /* (s_i + s_j)/p_i */
            if (ISZ(rp, i) && ISZ(rp, j)) continue;
            acb_add(num, ROOT(rp, i), ROOT(rp, j), PREC); acb_div(arg, num, den, PREC); bw(b, arg); arb_add(S1, S1, b, PREC);
        }
        for (slong k = 0; k < nR; k++) {                           /* (s_i - r_k)/p_i */
            if (ISZ(rp, i) && ISZ(rr, k)) continue;
            acb_sub(num, ROOT(rp, i), ROOT(rr, k), PREC); acb_div(arg, num, den, PREC); bw(b, arg); arb_add(S2, S2, b, PREC);
        }
    }
    for (slong j = 0; j < nP; j++) {
        acb_sub(den, half, ROOT(rp, j), PREC);                     /* q_j = lam/2 - s_j */
        for (slong k = 0; k < nR; k++) {                           /* (-s_j - r_k)/q_j */
            if (ISZ(rp, j) && ISZ(rr, k)) continue;
            acb_add(num, ROOT(rp, j), ROOT(rr, k), PREC); acb_neg(num, num); acb_div(arg, num, den, PREC); bw(b, arg); arb_add(S3, S3, b, PREC);
        }
    }
    arb_sub(S1, S1, S2, PREC); arb_add(S1, S1, S3, PREC); arb_mul_si(S1, S1, 3, PREC);
    bw(b, pi0); arb_div_si(b, b, 3, PREC); arb_add(out, S1, b, PREC);
    acb_clear(zero); acb_clear(half); acb_clear(mh); acb_clear(pv); acb_clear(rv); acb_clear(pi0); acb_clear(num); acb_clear(den); acb_clear(arg);
    arb_clear(S1); arb_clear(S2); arb_clear(S3); arb_clear(b);
}

/* L(2, chi_D) = f^-2 sum_{a=1}^{f} chi_D(a) zeta(2, a/f) */
static void L2(arb_t out, slong D) {
    slong f = D < 0 ? -D : D; acb_t s2, a, z, tot; fmpz_t Df, x;
    acb_init(s2); acb_init(a); acb_init(z); acb_init(tot); fmpz_init_set_si(Df, D); fmpz_init(x);
    acb_set_si(s2, 2);
    for (slong i = 1; i <= f; i++) {
        fmpz_set_si(x, i); int c = fmpz_kronecker(Df, x);
        if (!c) continue;
        acb_set_si(a, i); acb_div_si(a, a, f, PREC); acb_hurwitz_zeta(z, s2, a, PREC);
        if (c > 0) acb_add(tot, tot, z, PREC); else acb_sub(tot, tot, z, PREC);
    }
    acb_div_si(tot, tot, f, PREC); acb_div_si(tot, tot, f, PREC); arb_set(out, acb_realref(tot));
    acb_clear(s2); acb_clear(a); acb_clear(z); acb_clear(tot); fmpz_clear(Df); fmpz_clear(x);
}

/* ---------- R(h1)(tau0) ---------- */
static slong sigma(slong n, int m) { slong t = 0; for (slong d = 1; d <= n; d++) if (n % d == 0) { slong p = 1; for (int j = 0; j < m; j++) p *= d; t += p; } return t; }

static void majorant(arb_t F, arb_t r) {     /* F >= (1 + 504 sum s5 r^k)(1 - 240 sum s3 r^k)^(-1/2), r = 0.0035 */
    const slong K = 40; arb_t S[2], t, q, tail, rk; int ms[2] = {3, 5};
    arb_init(t); arb_init(q); arb_init(tail); arb_init(rk);
    arb_set_si(r, 35); arb_div_si(r, r, 10000, PREC);
    for (int u = 0; u < 2; u++) {
        int m = ms[u]; arb_init(S[u]); arb_one(rk);
        for (slong k = 1; k <= K; k++) { arb_mul(rk, rk, r, PREC); arb_mul_si(t, rk, sigma(k, m), PREC); arb_add(S[u], S[u], t, PREC); }
        arb_set_si(q, K + 2); arb_div_si(q, q, K + 1, PREC); arb_pow_ui(q, q, m + 1, PREC); arb_mul(q, q, r, PREC);   /* ratio */
        arb_set_si(tail, K + 1); arb_pow_ui(tail, tail, m + 1, PREC); arb_mul(tail, tail, rk, PREC); arb_mul(tail, tail, r, PREC);
        arb_sub_si(q, q, 1, PREC); arb_neg(q, q); arb_div(tail, tail, q, PREC);
        arb_add_error(S[u], tail);                    /* sigma_m(k) <= k^(m+1) beyond K */
    }
    arb_mul_si(t, S[0], 240, PREC); arb_sub_si(t, t, 1, PREC); arb_neg(t, t);          /* 1 - 240 S3 */
    if (!arb_is_positive(t)) { fprintf(stderr, "majorant: 1 - 240 S3 not positive\n"); exit(1); }
    arb_rsqrt(t, t, PREC); arb_mul_si(F, S[1], 504, PREC); arb_add_si(F, F, 1, PREC); arb_mul(F, F, t, PREC);
    arb_clear(S[0]); arb_clear(S[1]); arb_clear(t); arb_clear(q); arb_clear(tail); arb_clear(rk);
}

static void R_h1(arb_t out, arb_t y, slong d, int x0half, slong N) {
    fmpq_poly_t e4, e6, g; fmpq_poly_init(e4); fmpq_poly_init(e6); fmpq_poly_init(g);
    fmpq_poly_set_si(e4, 1); fmpq_poly_set_si(e6, 1);
    for (slong n = 1; n <= N; n++) { fmpq_poly_set_coeff_si(e4, n, 240 * sigma(n, 3)); fmpq_poly_set_coeff_si(e6, n, -504 * sigma(n, 5)); }
    fmpq_poly_invsqrt_series(g, e4, N + 1); fmpq_poly_mullow(g, g, e6, N + 1);
    if (!fmpz_is_one(fmpq_poly_denref(g))) { fprintf(stderr, "h1 not integral\n"); exit(1); }
    arb_t pi, t, u, ser, F, r, rho, tail, x; arb_init(pi); arb_init(t); arb_init(u); arb_init(ser); arb_init(F); arb_init(r); arb_init(rho); arb_init(tail); arb_init(x);
    arb_const_pi(pi, PREC); arb_sqrt_ui(y, d, PREC); arb_mul_2exp_si(y, y, -1);
    if (x0half) { arb_one(x); arb_mul_2exp_si(x, x, -1); } else arb_zero(x);
    /* pi^2 y^2 / 90 - 62 zeta(3) / (240 pi y) */
    arb_mul(out, pi, y, PREC); arb_sqr(out, out, PREC); arb_div_si(out, out, 90, PREC);
    arb_zeta_ui(t, 3, PREC); arb_mul_si(t, t, 62, PREC); arb_mul(u, pi, y, PREC); arb_mul_si(u, u, 240, PREC); arb_div(t, t, u, PREC);
    arb_sub(out, out, t, PREC);
    for (slong n = 1; n <= N; n++) {
        arb_mul(u, pi, y, PREC); arb_mul_si(u, u, 2 * n, PREC);                     /* 2 pi n y */
        arb_inv(t, u, PREC); arb_add_si(t, t, 1, PREC);                              /* 1 + 1/(2 pi n y) */
        arb_neg(u, u); arb_exp(u, u, PREC); arb_mul(t, t, u, PREC);
        arb_mul(u, pi, x, PREC); arb_mul_si(u, u, 2 * n, PREC); arb_cos(u, u, PREC); arb_mul(t, t, u, PREC);
        arb_mul_fmpz(t, t, fmpq_poly_numref(g) + n, PREC); arb_div_si(t, t, n, PREC); arb_div_si(t, t, n, PREC);
        arb_add(ser, ser, t, PREC);
    }
    arb_div_si(ser, ser, 120, PREC); arb_add(out, out, ser, PREC);
    majorant(F, r);
    arb_mul(rho, pi, y, PREC); arb_mul_2exp_si(rho, rho, 1); arb_neg(rho, rho); arb_exp(rho, rho, PREC); arb_div(rho, rho, r, PREC);
    arb_t one; arb_init(one); arb_one(one);
    if (!arb_lt(rho, one)) { fprintf(stderr, "tail: rho >= 1\n"); exit(1); }
    arb_pow_ui(tail, rho, N + 1, PREC); arb_sub_si(t, rho, 1, PREC); arb_neg(t, t); arb_div(tail, tail, t, PREC);
    arb_mul(u, pi, y, PREC); arb_mul_si(u, u, 2 * (N + 1), PREC); arb_inv(u, u, PREC); arb_add_si(u, u, 1, PREC);
    arb_mul(tail, tail, u, PREC); arb_mul(tail, tail, F, PREC); arb_div_si(tail, tail, 120, PREC);
    arb_div_si(tail, tail, (N + 1) * (N + 1), PREC);
    arf_t ub; arf_init(ub); arb_get_ubound_arf(ub, tail, PREC); arb_set_arf(t, ub); arb_add_error(out, t); arf_clear(ub);
    arb_clear(one); arb_clear(pi); arb_clear(t); arb_clear(u); arb_clear(ser); arb_clear(F); arb_clear(r); arb_clear(rho); arb_clear(tail); arb_clear(x);
    fmpq_poly_clear(e4); fmpq_poly_clear(e6); fmpq_poly_clear(g);
}

/* ---------- one section ---------- */
static int certify(slong d, fmpz_poly_t P, fmpz_poly_t R, slong w0n, slong w0d, slong disc, slong ra, slong rb, const char *Mstr) {
    int ok = hesse_ok(P, R, w0n, w0d);
    roots_t rp, rr; get_roots(&rp, P); get_roots(&rr, R);
    acb_t lam; arb_t Dp, Dm, Dchi, L, rD, t, sep, target, diff, ratio, Rv, y; fmpz_t M;
    acb_init(lam); arb_init(Dp); arb_init(Dm); arb_init(Dchi); arb_init(L); arb_init(rD); arb_init(t); arb_init(sep); arb_init(target);
    arb_init(diff); arb_init(ratio); arb_init(Rv); arb_init(y); fmpz_init(M);
    /* lambda = i sqrt(-4 w0): -4 w0 = -4 w0n / w0d > 0 */
    arb_set_si(t, -4 * w0n); arb_div_si(t, t, w0d, PREC); arb_sqrt(t, t, PREC);
    arb_zero(acb_realref(lam)); arb_set(acb_imagref(lam), t);
    D_beta(Dp, P, R, &rp, &rr, lam); acb_neg(lam, lam); D_beta(Dm, P, R, &rp, &rr, lam);
    arb_sub(Dchi, Dp, Dm, PREC); arb_mul_2exp_si(Dchi, Dchi, -1);
    L2(L, disc);
    arb_abs(rD, Dchi); arb_sqrt_ui(t, disc < 0 ? -disc : disc, PREC); arb_mul(t, t, L, PREC); arb_div(rD, rD, t, PREC);
    arb_set_si(target, ra); arb_div_si(target, target, rb, PREC);
    fmpz_set_str(M, Mstr, 10); arb_set_fmpz(sep, M); arb_mul_si(sep, sep, rb, PREC); arb_inv(sep, sep, PREC);
    /* (A): target in enclosure and diameter < 1/(b M) */
    arb_sub(diff, rD, target, PREC);
    int A = arb_contains_zero(diff);
    arb_get_rad_arb(t, rD); arb_mul_2exp_si(t, t, 1);
    A = A && arb_lt(t, sep);
    R_h1(Rv, y, d, d % 2, 160);
    arb_abs(ratio, Dchi); arb_mul(t, y, Rv, PREC); arb_div(ratio, ratio, t, PREC);
    arb_t lo, hi; arb_init(lo); arb_init(hi); arb_set_si(lo, 20); arb_set_si(hi, 60);
    int B = arb_gt(ratio, lo) && arb_lt(ratio, hi), C = arb_is_positive(Rv);
    printf("|D| = %3ld: hesse %s  r_D = %ld/%ld  enclosure ", d, ok ? "ok" : "FAIL", ra, rb); arb_printn(rD, 25, 0);
    arb_get_rad_arb(t, rD); printf("\n          radius "); arb_printn(t, 3, ARB_STR_NO_RADIUS);
    printf("  needed < "); arb_printn(sep, 3, ARB_STR_NO_RADIUS);
    arb_sub_si(t, ratio, 40, PREC); printf("  ratio-40 "); arb_printn(t, 3, 0);
    printf("  R(h1) "); arb_printn(Rv, 12, 0);
    int all = ok && A && B && C;
    printf("\n          %s\n", all ? "CERTIFIED" : "FAILED");
    arb_clear(lo); arb_clear(hi);
    acb_clear(lam); arb_clear(Dp); arb_clear(Dm); arb_clear(Dchi); arb_clear(L); arb_clear(rD); arb_clear(t); arb_clear(sep); arb_clear(target);
    arb_clear(diff); arb_clear(ratio); arb_clear(Rv); arb_clear(y); fmpz_clear(M);
    _acb_vec_clear(rp.z, rp.n > 0 ? rp.n : 1); _acb_vec_clear(rr.z, rr.n > 0 ? rr.n : 1);
    return all;
}

int main(int argc, char **argv) {
    if (argc > 1) PREC = atol(argv[1]);
    printf("certify_level1 (C, FLINT %s), working precision %ld bits\n", FLINT_VERSION, PREC);
    const char *M67 = "260000000000000000000", *M163 = "18000000000000000000000000000000000000000000000000000000000000";
    fmpz_poly_t P, R; fmpz_poly_init(P); fmpz_poly_init(R);
    int all = 1;
    /* |D| = 7: P = -3/2 - s, R = -3/4 - s^2 (scaled by 4; the Hesse identity is homogeneous), w0 = -15/4 */
    { slong p[] = {-6, -4}, r[] = {-3, 0, -4}; poly_from_si(P, p, 2); poly_from_si(R, r, 3); all &= certify(7, P, R, -15, 4, -15, 5, 4, M67); }
    /* |D| = 11: P = s(s^2 - 4s + 7), R = s^2(s^2 + 3), w0 = -8 */
    { slong p[] = {0, 7, -4, 1}, r[] = {0, 0, 3, 0, 1}; poly_from_si(P, p, 4); poly_from_si(R, r, 5); all &= certify(11, P, R, -8, 1, -8, 16, 3, M67); }
    /* |D| = 19: P = s(s^2 + 3s + 27)(s^2 + 9s + 27), R = -s^2(s^4 + 21 s^2 + 81), w0 = -24 */
    { slong p[] = {0, 729, 324, 81, 12, 1}, r[] = {0, 0, -81, 0, -21, 0, -1}; poly_from_si(P, p, 6); poly_from_si(R, r, 7); all &= certify(19, P, R, -24, 1, -24, 8, 1, M67); }
    /* |D| = 43, 67, 163 from the data files */
    struct { slong d, w0, disc, a, b; const char *M; } J[] = {{43, -240, -15, 30, 1, NULL}, {67, -1320, -1320, 110, 13, NULL}, {163, -160080, -40020, 3335, 578, NULL}};
    for (int i = 0; i < 3; i++) {
        char fn[128]; snprintf(fn, sizeof fn, "../data/level1_section_d%ld.json", J[i].d);
        if (!poly_from_json(P, fn, "P") || !poly_from_json(R, fn, "R")) { fprintf(stderr, "cannot read %s\n", fn); return 2; }
        all &= certify(J[i].d, P, R, J[i].w0, 1, J[i].disc, J[i].a, J[i].b, J[i].d == 163 ? M163 : M67);
    }
    printf("%s\n", all ? "ALL CERTIFIED" : "SOME CHECK FAILED");
    fmpz_poly_clear(P); fmpz_poly_clear(R); flint_cleanup();
    return all ? 0 : 1;
}
