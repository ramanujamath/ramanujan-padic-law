"""Level-1 family (1/2)(1/6)(5/6): the exact regulator behind the constant c.

The constant c of the mod p^4 law (notes/level1_construction.tex, eq. (1.1)) is

    c = -(25/3) * z * A * X(tau0) / ( sqrt(1-z) * L(2, chi_D) ),        25/3 = 120*gamma_6,

and this script checks the closed form of X found in December 2026:

    X(tau) = (pi^2/90) y^2  -  L(h,3)/(240 pi y)
             + (1/120) sum_{n>=1} h_n n^{-2} (1 + 1/(2 pi n y)) e^{-2 pi n y} cos(2 pi n x),

    h = E6 / E4^{1/2} = F^2 sqrt(1-z) = sum h_n q^n,   F = E4^{1/2} = 3F2(1/6,1/2,5/6;1,1;z),
    L(h,3) = 62 zeta(3)   (regularized Mellin transform; checked here to 30 digits).

The same formula with h replaced by the weight-4 Eisenstein series
h_l = (l^2 E4(l tau) - E4(tau))/(l^2 - 1) of level l is, identically, the level-l regulator
2 (G(l tau) - G(tau))/(l^2 - 1) of the manuscript, with L(h_l,3) = 120 zeta(3)/(l(l+1)); and
h_l = F_l^2 sqrt(1-z) for l = 2, 3, 4 as well (checked here to 30 coefficients).

Checks:
  1. X(tau0) from the formula against data/level1_deltaX.json (45 digits), all 11 series.
  2. c from the formula against data/law_table_level1.csv (60 digits), all 11 series.
  3. L(h,3) = 62 zeta(3).
  4. h_l = F_l^2 sqrt(1 - z_l) at levels 1, 2, 3, 4 (exact power series).
Requires mpmath and sympy.  Runs in under a minute.
"""
import csv, json, os
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
NT = 70  # number of q-coefficients


# ---------- exact power series in q ----------
def sig(k, n):
    return sum(e ** k for e in range(1, n + 1) if n % e == 0)


def mul(a, b, M):
    c = [Fr(0)] * M
    for i in range(M):
        if a[i]:
            for j in range(M - i):
                c[i + j] += a[i] * b[j]
    return c


def pw(f, al, M):
    """f^al for a series with f[0] = 1."""
    g = [Fr(0)] * M
    g[0] = Fr(1)
    for n in range(1, M):
        g[n] = sum((al * k - (n - k)) * f[k] * g[n - k] for k in range(1, n + 1)) / n
    return g


def E4s(M):
    return [Fr(1)] + [Fr(240 * sig(3, n)) for n in range(1, M)]


def E6s(M):
    return [Fr(1)] + [Fr(-504 * sig(5, n)) for n in range(1, M)]


def h_level1(M):
    return mul(E6s(M), pw(E4s(M), Fr(-1, 2), M), M)


# ---------- the closed form ----------
def X_closed(x, y, H, L3):
    s = mp.pi ** 2 / 90 * y ** 2 - L3 / (240 * mp.pi * y)
    for n in range(1, len(H)):
        t = 2 * mp.pi * n * y
        s += mp.mpf(int(H[n])) / (120 * n ** 2) * mp.exp(-t) * (1 + 1 / t) * mp.cos(2 * mp.pi * n * x)
    return s


def L2(D):
    f = abs(D)
    return mp.fsum(mp.mpf(int(sp.kronecker_symbol(D, a))) * mp.zeta(2, mp.mpf(a) / f) for a in range(1, f + 1)) / f ** 2


def L3_regularized(H):
    """L(h,3) = (2pi)^3/Gamma(3) * Lambda(3), Lambda(s) = int_1^oo (h(iy)-1)(y^{s-1} - y^{3-s}) dy - 1/(s-4) - 1/s,
    using h(i/y) = -y^4 h(iy) on the imaginary axis."""
    Hm = [mp.mpf(int(v)) for v in H]
    f = lambda y: mp.fsum(Hm[n] * mp.exp(-2 * mp.pi * n * y) for n in range(1, len(Hm)))
    I = mp.quad(lambda y: f(y) * (y ** 2 - 1), [1, 1.5, 2, 3, 5, mp.inf])
    return 4 * mp.pi ** 3 * (I + mp.mpf(2) / 3)


def main():
    mp.mp.dps = 70
    H = h_level1(NT)
    assert all(v.denominator == 1 for v in H)
    print('h = E6/E4^(1/2) =', ' + '.join(f'({int(v)})q^{n}' for n, v in enumerate(H[:5])), '+ ...')

    # 3. L(h,3)
    mp.mp.dps = 45
    L3 = L3_regularized(H)
    print(f'\n[3] L(h,3)/zeta(3) = {mp.nstr(L3 / mp.zeta(3), 32)}   (claim: 62)')
    mp.mp.dps = 70
    L3 = 62 * mp.zeta(3)

    # 1. and 2.
    dX = json.load(open(os.path.join(data, 'level1_deltaX.json')))
    print('\n[1,2]  d   |X_closed/X_table - 1|   c_table      |c_closed/c_table - 1|')
    worst1 = worst2 = 0
    for r in csv.DictReader(open(os.path.join(data, 'law_table_level1.csv'))):
        d = int(r['d'])
        x = mp.mpf(0) if d % 4 == 0 else mp.mpf(1) / 2
        y = mp.sqrt(d) / 2
        X = X_closed(x, y, H, L3)
        e1 = abs(X / mp.mpf(dX[str(d)]['X']) - 1)
        A = int(r['polynomial'].replace('n', '').split('+')[0])
        zf, cf, D = Fr(r['z']), Fr(r['c']), int(r['chi=psi (disc)'])
        z = mp.mpf(zf.numerator) / zf.denominator
        c = -(mp.mpf(25) / 3) * z * A * X / (mp.sqrt(1 - z) * L2(D))
        e2 = abs(c / (mp.mpf(cf.numerator) / cf.denominator) - 1)
        worst1, worst2 = max(worst1, e1), max(worst2, e2)
        print(f'      {d:4d}   {mp.nstr(e1, 3):>10s}            {str(cf):>9s}   {mp.nstr(e2, 3):>10s}')
    print(f'      worst: {mp.nstr(worst1, 3)} (table has 45 digits), {mp.nstr(worst2, 3)}')

    # 4. h_l = F_l^2 sqrt(1 - z_l)
    M = 30
    one = [Fr(1)] + [Fr(0)] * (M - 1)
    E4, E2 = E4s(M), [Fr(1)] + [Fr(-24 * sig(1, n)) for n in range(1, M)]

    def dil(a, k):
        r = [Fr(0)] * M
        for i in range(M):
            if i * k < M:
                r[i * k] = a[i]
        return r

    def hyp(s, z):
        tot, zp, co = one[:], one[:], Fr(1)
        for n in range(1, M):
            co *= Fr(2 * n - 1, 2 * n) * (Fr(1, s) + n - 1) * (1 - Fr(1, s) + n - 1) / (n * n)
            zp = mul(zp, z, M)
            tot = [t + co * v for t, v in zip(tot, zp)]
        return tot

    def solve_z(s, Fw):  # z(q) with 3F2(z(q)) = F(q), z = O(q)
        z = [Fr(0)] * M
        c1 = Fr(1, 2) * Fr(1, s) * (1 - Fr(1, s))
        for n in range(1, M):
            z[n] = (Fw[n] - hyp(s, z)[n]) / c1
        return z

    th = [Fr(0)] * M
    for n in range(-6, 7):
        if n * n < M:
            th[n * n] += 1
    a3 = [Fr(1)] + [Fr(6 * sum((1 if e % 3 == 1 else -1 if e % 3 == 2 else 0)
                              for e in range(1, n + 1) if n % e == 0)) for n in range(1, M)]
    fams = {  # level: (s, F as a q-series, h)
        1: (6, pw(E4, Fr(1, 2), M), mul(E6s(M), pw(E4, Fr(-1, 2), M), M)),
        2: (4, [2 * u - v for u, v in zip(dil(E2, 2), E2)], None),
        3: (3, mul(a3, a3, M), None),
        4: (2, mul(mul(th, th, M), mul(th, th, M), M), None),
    }
    print('\n[4] h = F^2 sqrt(1-z) (30 coefficients):')
    for l, (s, Fw, h) in fams.items():
        if h is None:
            h = [(l * l * u - v) / (l * l - 1) for u, v in zip(dil(E4, l), E4)]
        z = solve_z(s, Fw)
        rhs = mul(mul(Fw, Fw, M), pw([u - v for u, v in zip(one, z)], Fr(1, 2), M), M)
        name = 'E6/E4^(1/2)' if l == 1 else f'({l*l}E4({l}t)-E4)/{l*l-1}'
        print(f'      level {l}: z = {int(z[1])}q + ...,  h = {name:22s}  {"OK" if h == rhs else "FAILS"}')


if __name__ == '__main__':
    main()
