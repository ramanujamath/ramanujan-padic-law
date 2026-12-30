"""(C_hi) through its negative-z siblings (brief notes/handoff_2026-12-30c_2_Chi_negz.md), round 1.

For the rows of Table tab:series (main paper) with z < 0 and s = 3, 4 (Rows 5, 9, 10, 11, 13, 16, 17, 21, 22, 23, 24, 25):
  T_p = sum_{k<p} (A k + B) a_k z^k, a_k = (1/2)_k (1/s)_k (1-1/s)_k / k!^3, T_hi = sum_{h<k<p}, h = (p-1)/2,
  mu_p = T_hi / (chi(p) p^2) mod p   (the normalization of tab:halfsplit; for Row 10, mu_p = P_2).
(1) mu_p computed in exact p-adic arithmetic (valuation + unit mod p^5); also checked: T_hi == z^(h+1) a_(h+1) Sigma_z (mod p^3)
    with Sigma_z = sum_{n<h} (B + A(n+1/2)) b_n z^n, b_n = a(n+1/2)/a(1/2) (the reduction of rem:leg8748Chi for every row).
(2) fit of mu_p in {q_p(l) : l | 6 z} (Row 16 also needs Q(sqrt7) logs, as in tab:halfsplit; it is only reported), at all
    admissible primes 19 <= p < PMAX (default 400); for each law: the coefficient c of q_p(1/|z|) when 1/|z| has a prime
    factor >= 5 (then c is forced), and the remainder after removing c q_p(1/|z|).
(3) the WZ pair at z = -9/16 (Guillera's, recovered by scripts/wz_scan/wzg2.c, single kernel C2, t=(-1,1,1,0,1,3,3,0),
    phi = (1/6)_k(5/6)_k/k!^2, y = 1/4): exact identity G(n,k+1)-G(n,k) = F(n+1,k)-F(n,k) as rational functions, and the
    p-adic valuation of sum_{h<n<p} G(n,K) for 0 <= K <= 3p at 23 <= p < 60 (never >= 3: telescoping in k does not reach
    the p^2 digit of T_hi);
(4) at 23 <= p < 110 (exact rationals): G(n,p) == -(35/36) G(n,0) (mod p^3) for every h < n < p with v_p(G(n,0)) = 2, and
    v_p(G(n,p)) >= 3 when v_p(G(n,0)) >= 3; hence T_hi (71/36) == sum_{k<p} (F(h+1,k) - F(p,k)) (mod p^3); both boundary sums
    are == -(37/72) chi_{-3}(p) p (mod p^2);
(5) Gamma_p round: at 29 <= p < 170, the valuations of the six sub-sums of each boundary sum over k in [j p/6, (j+1) p/6)
    (j = 0..5): for F(h+1,k): 1,1,0,0,1,>=1; for F(p,k): 1,1,1,1,2,>=3; and (sympy) the first-order term
    phi(k) 4^-k V(0,k)/((k+1/2)(3k+1)(3k+2)) of F(p,k)/p is not Gosper-summable in k;
(6) Clausen round (lem:halfmid at Row 10, w = 1/z = -80): for a in {1/3, 2/3} with N = (p-5)/6 (p = 5 mod 6, a = 1/3),
    N = (p-7)/6 (p = 1 mod 6, a = 2/3), the coefficients of the 3F2(a,a,a; a+1/2, 2a; w) for n <= N are those of F_N^2,
    F_N = truncation at N of 2F1(a/2,a/2; a+1/2; w), with f_i == (-1)^i C(M1,i)^2 / C(N,i) (mod p), a/2 == -M1; and none of
    F_N(w), theta F_N(w), F_N(w)^2, T_N(F_N^2)(w), theta T_N(F_N^2)(w) has a law in chi_D(p){1,q2,q3,q5}, D in
    {1,-15,5,-3,-1,15,3,-5}, at the primes 29 <= p < 500 (p = 1, resp. 5 mod 6 also separately).
"""
import sys, os
from fractions import Fraction as Fr
import sympy as sp
from sympy import primerange, kronecker_symbol as kr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import lll_fit, fq
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
F = Fr
ROWS = {5: (3, 5, 1, F(-9, 16), -3), 9: (3, 51, 7, F(-1, 16), -3), 10: (3, 9, 1, F(-1, 80), -15),
        11: (4, 20, 3, F(-1, 4), -4), 13: (4, 28, 3, F(-1, 48), -3), 16: (4, 65, 8, F(-256, 3969), -7),
        17: (4, 260, 23, F(-1, 324), -4), 21: (4, 21460, 1123, F(-1, 882 ** 2), -4), 22: (4, 644, 41, F(-1, 25920), -20),
        23: (3, 615, 53, F(-1, 1024), -3), 24: (3, 165, 13, F(-1, 3024), -7), 25: (3, 14151, 827, F(-1, 250000), -3)}

def vp(x, p):
    e = 0
    while x % p == 0: x //= p; e += 1
    return e, x

def mu(p, s, A, B, z, D, K=5):
    M = p ** K; h = (p - 1) // 2
    e, u = 0, 1; zz = z.numerator * pow(z.denominator, -1, M) % M
    T = Thi = 0; zk = 1; ah1 = None
    for k in range(p):
        val = (A * k + B) * u % M * zk % M * p ** e % M
        T = (T + val) % M
        if k > h: Thi = (Thi + val) % M
        if k == h + 1: ah1 = (e, u)
        e1, n1 = vp((2 * k + 1) * (s * k + 1) * (s * k + s - 1), p); e2, d1 = vp(2 * s * s * (k + 1) ** 3, p)
        e += e1 - e2; u = u * n1 % M * pow(d1, -1, M) % M; zk = zk * zz % M
    ch = kr(D, p)
    assert (T - B * ch * p) % (p * p) == 0 and Thi % (p * p) == 0
    m = (Thi // (p * p)) * ch % p
    # reduction to Sigma_z (mod p): T_hi/p^2 == z^(h+1) (a_(h+1)/p^2) Sigma_z
    Sg = 0; b = 1; zn = 1; zp = zz % p
    for n in range(h):
        Sg = (Sg + (B + A * (2 * n + 1) * pow(2, -1, p)) * b * zn) % p
        num = (n + 1) * (2 * s * n + s + 2) * (2 * s * n + 3 * s - 2) * 8; den = 4 * s * s * (2 * n + 3) ** 3
        if n < h - 1: b = b * num % p * pow(den, -1, p) % p
        zn = zn * zp % p
    assert ah1[0] == 2
    red = pow(zp, h + 1, p) * (ah1[1] % p) * Sg % p == (Thi // (p * p)) % p
    return m, red

def law(rows, primes):
    feats = [[fq(l, p) for p, _ in rows] for l in primes]
    for v in lll_fit(rows[:40], feats):
        c = [Fr(v[i], v[-1]) for i in range(len(primes))]
        try:
            if all((sum(ci.numerator * pow(ci.denominator, -1, p) * fq(l, p) for ci, l in zip(c, primes)) - r) % p == 0 for p, r in rows):
                return dict(zip(primes, c))
        except ValueError: pass
    return None

def wz_check():
    n, k = sp.symbols('n k'); H = sp.Rational(1, 2); T3 = sp.Rational(1, 3); z = sp.Rational(-9, 16); y = sp.Rational(1, 4)
    rN = (H+n-k)*(T3+n+k)*(2*T3+n+k)*(H+n+3*k)/((n+1)*(n+k+1)*(n+3*k+1)*(H+n))
    rK = ((sp.Rational(1, 6)+k)*(sp.Rational(5, 6)+k)/(k+1)**2)*(-H-k)/(n-k-H)*(T3+n+k)/(T3+k)*(2*T3+n+k)/(2*T3+k)*(k+1)/(n+k+1) \
        * (3*k+1)*(3*k+2)*(3*k+3)/((n+3*k+1)*(n+3*k+2)*(n+3*k+3))*(n+3*k+H)*(n+3*k+3*H)*(n+3*k+5*H)/((3*k+H)*(3*k+3*H)*(3*k+5*H))
    R = ((1+5*n)*(n+H) + k*(6*k+16*n+7)/2)/(n+H)
    V = (324*k**3+540*k**2*n+324*k**2+252*k*n**2+432*k*n+75*k+36*n**3+108*n**2+79*n-1)/9
    S = n*V/((n-k-H)*(n+3*k+1)*(n+3*k+2))
    return sp.simplify(sp.together(y*rK*R.subs(k, k+1) - R - (z*rN*S.subs(n, n+1) - S))) == 0

def wz_vals(p):
    H = Fr(1, 2); T3 = Fr(1, 3); z = Fr(-9, 16); y = Fr(1, 4)
    def poch(c, m):
        r = Fr(1)
        if m >= 0:
            for j in range(m): r *= c + j
        else:
            for j in range(1, -m + 1): r /= c - j
        return r
    def G(nn, kk):
        Bv = (poch(Fr(1, 6), kk)*poch(Fr(5, 6), kk)/poch(Fr(1), kk)**2*poch(H, nn-kk)/poch(H, -kk)*poch(T3, nn+kk)/poch(T3, kk)
              * poch(2*T3, nn+kk)/poch(2*T3, kk)/poch(Fr(1), nn)*poch(Fr(1), kk)/poch(Fr(1), nn+kk)*poch(Fr(1), 3*kk)/poch(Fr(1), nn+3*kk)
              * poch(H, nn+3*kk)/poch(H, 3*kk)/poch(H, nn))
        return z**nn*y**kk*Bv*((1+5*nn)*(nn+H)+kk*Fr(6*kk+16*nn+7, 2))/(nn+H)
    def v(x):
        if x == 0: return 99
        e = 0; a, b = x.numerator, x.denominator
        while a % p == 0: a //= p; e += 1
        while b % p == 0: b //= p; e -= 1
        return e
    h = (p - 1) // 2
    return max(v(sum(G(nn, K) for nn in range(h + 1, p))) for K in range(0, 3 * p + 1))

def wz_ranges(p):
    """part (5): valuations of the sixth-range sub-sums of the two boundary sums"""
    H = Fr(1, 2); T3 = Fr(1, 3); z = Fr(-9, 16); y = Fr(1, 4)
    def poch(c, m):
        r = Fr(1)
        if m >= 0:
            for j in range(m): r *= c + j
        else:
            for j in range(1, -m + 1): r /= c - j
        return r
    def Fk(nn, kk):
        Bv = (poch(Fr(1, 6), kk)*poch(Fr(5, 6), kk)/poch(Fr(1), kk)**2*poch(H, nn-kk)/poch(H, -kk)*poch(T3, nn+kk)/poch(T3, kk)
              * poch(2*T3, nn+kk)/poch(2*T3, kk)/poch(Fr(1), nn)*poch(Fr(1), kk)/poch(Fr(1), nn+kk)*poch(Fr(1), 3*kk)/poch(Fr(1), nn+3*kk)
              * poch(H, nn+3*kk)/poch(H, 3*kk)/poch(H, nn))
        V = Fr(324*kk**3+540*kk**2*nn+324*kk**2+252*kk*nn**2+432*kk*nn+75*kk+36*nn**3+108*nn**2+79*nn-1, 9)
        return z**nn*y**kk*Bv*nn*V/((nn-kk-H)*(nn+3*kk+1)*(nn+3*kk+2))
    def v(x):
        if x == 0: return 99
        e = 0; a, b = x.numerator, x.denominator
        while a % p == 0: a //= p; e += 1
        while b % p == 0: b //= p; e -= 1
        return e
    h = (p - 1) // 2; br = [0] + [(j * p) // 6 + 1 for j in range(1, 6)] + [p]
    return tuple(tuple(v(sum(Fk(N, kk) for kk in range(br[r], br[r + 1]))) for r in range(6)) for N in (h + 1, p))

def clausen_checks():
    """part (6)"""
    from fit_p2 import lll_fit as LL
    from sympy import jacobi_symbol as js
    from math import comb as C
    w = Fr(-80); ok_struct = True; data = {k: [] for k in ('F', 'thF', 'FF', 'TQ', 'TQth')}
    def fr(x, p): return x.numerator * pow(x.denominator, -1, p) % p
    for p in primerange(29, 500):
        a = Fr(1, 3) if p % 6 == 5 else Fr(2, 3); N = (p - 5) // 6 if p % 6 == 5 else (p - 7) // 6
        ok_struct &= fr(a + Fr(1, 2) + N, p) == 0 and all(fr(a + Fr(1, 2) + j, p) for j in range(N))
        M1 = next(m for m in range(p) if fr(a / 2 + m, p) == 0); ww = fr(w, p)
        f = [1]; c3 = [1]
        for n in range(N):
            f.append(f[-1] * fr((a/2 + n)**2 / ((n + 1)*(a + Fr(1, 2) + n)), p) % p)
            c3.append(c3[-1] * fr((a + n)**3 / ((n + 1)*(a + Fr(1, 2) + n)*(2*a + n)), p) % p)
        ok_struct &= all(f[i] == (-1)**i * C(M1, i)**2 * pow(C(N, i), -1, p) % p for i in range(N + 1))
        sq = [0] * (N + 1)
        for i in range(N + 1):
            for j in range(N + 1 - i): sq[i + j] = (sq[i + j] + f[i] * f[j]) % p
        ok_struct &= sq == c3
        Fv = sum(f[n] * pow(ww, n, p) for n in range(N + 1)) % p
        vals = {'F': Fv, 'thF': sum(n * f[n] * pow(ww, n, p) for n in range(N + 1)) % p, 'FF': Fv * Fv % p,
                'TQ': sum(sq[n] * pow(ww, n, p) for n in range(N + 1)) % p, 'TQth': sum(n * sq[n] * pow(ww, n, p) for n in range(N + 1)) % p}
        for k, v in vals.items(): data[k].append((p, v))
    def haslaw(r0):
        for Dd in (1, -15, 5, -3, -1, 15, 3, -5):
            basis = [lambda p, Dd=Dd: js(Dd % p, p)] + [lambda p, l=l, Dd=Dd: js(Dd % p, p) * fq(l, p) for l in (2, 3, 5)]
            feats = [[g(p) for p, _ in r0] for g in basis]
            for vv in LL(r0[:30], feats):
                c = [Fr(vv[i], vv[-1]) for i in range(4)]
                try:
                    if all((sum(ci.numerator * pow(ci.denominator, -1, p) * g(p) for ci, g in zip(c, basis)) - y) % p == 0 for p, y in r0): return True
                except ValueError: pass
        return False
    laws = {k: (haslaw(r), haslaw([x for x in r if x[0] % 6 == 1]), haslaw([x for x in r if x[0] % 6 == 5])) for k, r in data.items()}
    return ok_struct, laws

def wz_lambda(p):
    """part (4)"""
    H = Fr(1, 2); T3 = Fr(1, 3); z = Fr(-9, 16); y = Fr(1, 4)
    def poch(c, m):
        r = Fr(1)
        if m >= 0:
            for j in range(m): r *= c + j
        else:
            for j in range(1, -m + 1): r /= c - j
        return r
    def B(nn, kk):
        return (poch(Fr(1, 6), kk)*poch(Fr(5, 6), kk)/poch(Fr(1), kk)**2*poch(H, nn-kk)/poch(H, -kk)*poch(T3, nn+kk)/poch(T3, kk)
                * poch(2*T3, nn+kk)/poch(2*T3, kk)/poch(Fr(1), nn)*poch(Fr(1), kk)/poch(Fr(1), nn+kk)*poch(Fr(1), 3*kk)/poch(Fr(1), nn+3*kk)
                * poch(H, nn+3*kk)/poch(H, 3*kk)/poch(H, nn))
    def G(nn, kk): return z**nn*y**kk*B(nn, kk)*((1+5*nn)*(nn+H)+kk*Fr(6*kk+16*nn+7, 2))/(nn+H)
    def Fk(nn, kk):
        V = Fr(324*kk**3+540*kk**2*nn+324*kk**2+252*kk*nn**2+432*kk*nn+75*kk+36*nn**3+108*nn**2+79*nn-1, 9)
        return z**nn*y**kk*B(nn, kk)*nn*V/((nn-kk-H)*(nn+3*kk+1)*(nn+3*kk+2))
    def v(x):
        if x == 0: return 99
        e = 0; a, b = x.numerator, x.denominator
        while a % p == 0: a //= p; e += 1
        while b % p == 0: b //= p; e -= 1
        return e
    h = (p - 1) // 2; ok = True
    for nn in range(h + 1, p):
        g0 = G(nn, 0); g1 = G(nn, p)
        if v(g0) == 2: ok &= v(g1 + Fr(35, 36)*g0) >= 3
        else: ok &= v(g0) >= 3 and v(g1) >= 3
    T = sum(G(nn, 0) for nn in range(h + 1, p)); Sa = sum(Fk(h + 1, kk) for kk in range(p)); Sb = sum(Fk(p, kk) for kk in range(p))
    ok &= v(T*Fr(71, 36) - (Sa - Sb)) >= 3
    ch = kr(-3, p)
    ok &= v(Sa + Fr(37, 72)*ch*p) >= 2 and v(Sb + Fr(37, 72)*ch*p) >= 2
    return ok

if __name__ == '__main__':
    print('WZ pair at -9/16 (exact rational identity):', wz_check())
    for p in primerange(23, 60): print(f'  p={p}: max over 0<=K<=3p of v_p(sum_(h<n<p) G(n,K)) = {wz_vals(p)}')
    for p in primerange(23, 110): print(f'  p={p}: part (4) (G(n,p) == -35/36 G(n,0) on the upper half; boundary identity; boundary sums == -37/72 chi p):', wz_lambda(p), flush=True)
    exp_a, exp_b = (1, 1, 0, 0, 1, None), (1, 1, 1, 1, 2, None)
    okr = True
    for p in primerange(29, 170):
        a_, b_ = wz_ranges(p)
        okr &= all(x == e for x, e in zip(a_[:5], exp_a[:5])) and a_[5] >= 1 and all(x == e for x, e in zip(b_[:5], exp_b[:5])) and b_[5] >= 3
    kk = sp.symbols('k', integer=True, nonnegative=True)
    from sympy.concrete.gosper import gosper_term
    t = sp.rf(sp.Rational(1, 6), kk)*sp.rf(sp.Rational(5, 6), kk)/sp.factorial(kk)**2*sp.Rational(1, 4)**kk*(324*kk**3+324*kk**2+75*kk-1)/9/((kk+sp.Rational(1, 2))*(3*kk+1)*(3*kk+2))
    print('part (5): sixth-range valuations as stated at 29<=p<170:', okr, '  Gosper term of the first-order F(p,k)/p term:', gosper_term(t, kk))
    oks, laws = clausen_checks()
    print('part (6): N, binomial form of f_i, 3F2 coefficients = F_N^2 coefficients for n <= N:', oks, '  laws found (all, p=1 mod 6, p=5 mod 6):', laws)
    for r, (s, A, B, z, D) in ROWS.items():
        rows = []; redok = True
        for p in primerange(19, PMAX):
            if any(x % p == 0 for x in (z.numerator, z.denominator, (1 - z).numerator, A, B, D)): continue
            m, red = mu(p, s, A, B, z, D); rows.append((p, m)); redok &= red
        primes = sorted(set(sp.primefactors(6 * z.numerator * z.denominator)))
        L = law(rows, primes)
        inv = Fr(z.denominator, abs(z.numerator)); big = [l for l in sp.primefactors(inv.numerator * inv.denominator) if l >= 5]
        info = ''
        if L and big:
            l0 = big[0]; e0 = sp.multiplicity(l0, inv.numerator) - sp.multiplicity(l0, inv.denominator); c = L[l0] / e0
            rem = {l: L[l] - c * (sp.multiplicity(l, inv.numerator) - sp.multiplicity(l, inv.denominator)) for l in primes}
            info = f'  c = {c}, remainder {dict((l, str(v)) for l, v in rem.items() if v)}'
        print(f'Row {r}: s={s}, ({A}n+{B}), z={z}, chi_{D}: {len(rows)} primes, reduction to Sigma_z {redok}; law: '
              + (str({l: str(v) for l, v in L.items() if v}) if L else 'NONE in q_p(l), l | 6z') + info)
