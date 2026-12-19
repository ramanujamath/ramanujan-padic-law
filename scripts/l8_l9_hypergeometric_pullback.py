"""Hypergeometric pull-backs of the Zagier families (12,4,32) (L8) and (9,3,27) (L9), and the L8 series at 1/64.

(1) Exact ODE identities (sympy, no truncation):
    L8: f(t) = sum u_n t^n with (n+1)^2 u_{n+1} = (12n^2+12n+4)u_n - 32n^2 u_{n-1} satisfies
        f(t) = g2(t(1-4t)),          g2(s) = sum C(2k,k)^2 s^k = 2F1(1/2,1/2;1;16s);
    L9: f(t) for (9,3,27) satisfies
        f(t) = g3(-t^3/(1-3t)^3)/(1-3t),   g3(s) = sum C(2k,k)C(3k,k) s^k = 2F1(1/3,2/3;1;27s).
    Proof: the Zagier operator theta^2 - t(a theta^2 + a theta + b) + c t^2 (theta+1)^2 annihilates the right side,
    using only the hypergeometric ODE of g; both sides are the holomorphic solution with value 1 at 0.
(2) Composition with Clausen (g2^2 = sum C(2k,k)^3 y^k, y = s(1-16s); g3^2 = sum C(2k,k)^2 C(3k,k) y^k, y = s(1-27s))
    and with thm:clausen / thm:pullbacks of the paper: series check of F_C(x(t)) = (1-c t^2) R(t)^2 H(y(t)) and
    F_good(w(t)) = (1-4t) H(y(t)) (L8), to order t^40.
(3) Minimal polynomials of y at the CM points of the L8 and L9 series (all of degree 4).
(4) L8 at 1/64: S_p = sum_{n<p}(6n+1)C(2n,n)u_n/64^n and T_p = sum_{k<p}(6k+1)C(2k,k)^3/256^k:
    S_p == 2^{1-p} T_p - 4 p^3 L(3-p,chi_{-4})  (mod p^4),  L(3-p,chi_{-4}) = E_{p-3}/2, checked 7 <= p < PMAX;
    archimedean: sum (6n+1)C(2n,n)u_n/64^n = 8/pi = 2 * 4/pi.
Run: python3 -I scripts/l8_l9_hypergeometric_pullback.py [PMAX]"""
import sys
import sympy as sp
from math import comb
from fractions import Fraction as Fr
t, s = sp.symbols('t s')
G, G1 = sp.symbols('G G1')   # g(s), g'(s)
def check_ode(a, b, c, sfun, R, alpha, beta, lam):
    """g'' from 2F1(alpha,beta;1;lam s): s(1-lam s) g'' + (1 - (alpha+beta+1) lam s) g' - alpha beta lam g = 0."""
    g2 = sp.solve(sp.Symbol('g2') * s * (1 - lam * s) + (1 - (alpha + beta + 1) * lam * s) * G1 - alpha * beta * lam * G, sp.Symbol('g2'))[0]
    S = sfun; Sp = sp.diff(S, t)
    # F = R(t) g(S(t)); derivatives in t expressed via G, G1 at s=S
    F = R * G
    def dt(expr):
        # d/dt of an expression in t, G, G1 (with G = g(S), G1 = g'(S))
        return sp.diff(expr, t) + sp.diff(expr, G) * G1 * Sp + sp.diff(expr, G1) * g2.subs(s, S) * Sp
    th = lambda e: t * dt(e)
    F1 = th(F); F2 = th(F1)
    op = F2 - t * (a * F2 + a * F1 + b * F) + c * t ** 2 * (F2 + 2 * F1 + F)
    return sp.simplify(sp.together(op)) == 0
def zagier(a, b, c, N):
    u = [1, b]
    for n in range(1, N): u.append(((a * n * n + a * n + b) * u[n] - c * n * n * u[n - 1]) // (n + 1) ** 2)
    return u
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    print('(1) L8 ODE identity:', check_ode(12, 4, 32, t * (1 - 4 * t), sp.Integer(1), sp.Rational(1, 2), sp.Rational(1, 2), 16))
    print('(1) L9 ODE identity:', check_ode(9, 3, 27, -t ** 3 / (1 - 3 * t) ** 3, 1 / (1 - 3 * t), sp.Rational(1, 3), sp.Rational(2, 3), 27))
    # (2) series checks
    N = 40
    for name, (a, b, c, sf, Rf, H, lamy) in {
        'L8': (12, 4, 32, lambda T: T * (1 - 4 * T), lambda T: 1, lambda k: comb(2 * k, k) ** 3, 16),
        'L9': (9, 3, 27, lambda T: -T ** 3 / (1 - 3 * T) ** 3, lambda T: 1 / (1 - 3 * T), lambda k: comb(2 * k, k) ** 2 * comb(3 * k, k), 27)}.items():
        u = zagier(a, b, c, N + 2)
        v = [comb(2 * n, n) * u[n] for n in range(N + 2)]
        x = t * (1 - a * t + c * t ** 2) / (1 - c * t ** 2) ** 2
        y = sf(t) * (1 - lamy * sf(t))
        FC = sum(v[n] * x ** n for n in range(N))
        rhs = sum(H(k) * y ** k for k in range(N)) * Rf(t) ** 2 * (1 - c * t ** 2)
        d = sp.series(FC - rhs, t, 0, 25).removeO()
        print(f'(2) {name}: F_C(x(t)) = (1-{c}t^2) R(t)^2 H(y(t)) to O(t^25):', sp.expand(d) == 0)
    # good family of L8: (12,4,16,0), w = t(1-8t)/(1-4t)
    g = [1, 4]
    for n in range(2, 30): g.append(((2 * n - 1) * (12 * n * n - 12 * n + 4) * g[n - 1] - (n - 1) * 16 * (n - 1) ** 2 * g[n - 2]) // n ** 3)
    w = t * (1 - 8 * t) / (1 - 4 * t); y = t * (1 - 4 * t) * (1 - 8 * t) ** 2
    d = sp.series(sum(g[n] * w ** n for n in range(25)) - sum(comb(2 * k, k) ** 3 * y ** k for k in range(25)) * (1 - 4 * t), t, 0, 22).removeO()
    print('(2) L8 good family (12,4,16,0): F_good(w(t)) = (1-4t) H(y(t)) to O(t^22):', sp.expand(d) == 0)
    # (3) CM images
    Y = sp.symbols('Y')
    for fam, (a, c, sf, lamy, zs) in {'L8': (12, 32, lambda T: T * (1 - 4 * T), 16, ['1/64', '1/160', '1/800', '1/1600', '1/156832', '-1/128', '-1/768', '-1/1568', '-1/156800', '-1/32']),
                                      'L9': (9, 27, lambda T: -T ** 3 / (1 - 3 * T) ** 3, 27, ['-1/54', '-1/243', '1/640332'])}.items():
        for z0 in zs:
            z0 = sp.Rational(z0)
            num = sp.numer(sp.together(t * (1 - a * t + c * t ** 2) - z0 * (1 - c * t ** 2) ** 2))
            ye = sp.together(sf(t) * (1 - lamy * sf(t)))
            R = sp.resultant(num, sp.numer(ye) - Y * sp.denom(ye), t)
            print(f'(3) {fam} z={z0}: degrees of the factors of the minimal polynomial of y:', [sp.Poly(f, Y).degree() for f, m in sp.factor_list(sp.Poly(R, Y))[1]])
    # (4) L8 at 1/64
    ok = bad = 0
    for p in sp.primerange(7, PMAX):
        M = p ** 4
        u = [1, 4]
        for n in range(1, p - 1): u.append(((12 * n * n + 12 * n + 4) * u[n] - 32 * n * n * u[n - 1]) * pow((n + 1) ** 2, -1, M) % M)
        S = sum((6 * n + 1) * comb(2 * n, n) * u[n] * pow(64, -n, M) for n in range(p)) % M
        T = sum((6 * k + 1) * comb(2 * k, k) ** 3 * pow(256, -k, M) for k in range(p)) % M
        E = int(sp.euler(p - 3)) % M
        if (S - pow(2, 1 - p, M) * T + 2 * p ** 3 * E) % M == 0: ok += 1
        else: bad += 1
    print(f'(4) L8 at 1/64: S_p == 2^(1-p) T_p - 4p^3 L(3-p,chi_-4) mod p^4 at {ok} of {ok + bad} primes 7 <= p < {PMAX}')
    import mpmath as mm
    mm.mp.dps = 30
    u = zagier(12, 4, 32, 400)
    Sinf = sum(mm.mpf((6 * n + 1) * comb(2 * n, n) * u[n]) / mm.mpf(64) ** n for n in range(400))
    print('(4) archimedean: pi * sum (6n+1)C(2n,n)u_n/64^n =', mm.nstr(Sinf * mm.pi, 25))
