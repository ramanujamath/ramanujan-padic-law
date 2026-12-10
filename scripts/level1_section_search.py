"""Route (c), notes/level1_construction.tex Section 14.

The fibre x+y+z+1/(x y z^3) = lambda is, via X = z x, Y = z y, the base change of
X + Y + 1/(XY) = w  (Tate normal form y^2 + w x y + y = x^3 with x = -XY, 2y + w x + 1 = XY(X-Y))
along w = z(lambda - z).  The extra Neron-Severi class at a CM point is a section of the twist by
(w0 - w), w0 = lambda^2/4, w0^3 = j/64:   (w0 - w) g(w)^2 = x(w)^3 + (w x(w) + 1)^2 / 4.

This script (1) eliminates the coefficients of a degree-2 section and prints the condition on w0,
(2) solves it at w0 = 5 (d = 8), maps it to (x, y, z) and checks the K3 equation,
(3) prints the boundary data of the section: the residue point xi_8 at z = 0.
Usage: python3 level1_section_search.py
"""
import sympy as sp

w, w0 = sp.symbols('w w0')


def system(degx):
    xs = sp.symbols(f'x0:{degx + 1}')
    degg = (max(3 * degx, 2 * degx + 2) - 1) // 2
    gs = sp.symbols(f'g0:{degg + 1}')
    x = sum(c * w ** i for i, c in enumerate(xs)); g = sum(c * w ** i for i, c in enumerate(gs))
    return xs, gs, sp.Poly(sp.expand((w0 - w) * g ** 2 - (x ** 3 + (w * x + 1) ** 2 / 4)), w).all_coeffs()


if __name__ == '__main__':
    xs, gs, eqs = system(2)
    eqs = [sp.expand(e.subs(xs[2], sp.Rational(-1, 4))) for e in eqs]
    G = sp.groebner([e for e in eqs if e != 0], *xs[:2], *gs, w0, order='lex')
    print('condition on w0 (degree-2 sections):', sp.factor(G.exprs[-1]))

    sol = sp.solve([e.subs(w0, 5) for e in eqs if e.subs(w0, 5) != 0], [*xs[:2], *gs], dict=True)[0]
    xW = sp.expand((xs[0] + xs[1] * w - sp.Rational(1, 4) * w ** 2).subs(sol))
    g = sp.expand(sum(c * w ** i for i, c in enumerate(gs)).subs(sol))
    print('d = 8 section: x_W =', xW, '  g =', g)
    z = sp.symbols('z'); L = 2 * sp.sqrt(5); wz = z * (L - z)
    p = -xW.subs(w, wz); Dl = -2 * (z - L / 2) * g.subs(w, wz) / xW.subs(w, wz); s = wz - 1 / p
    x = sp.factor(sp.simplify((s + Dl) / 2 / z), extension=[sp.I, sp.sqrt(5)])
    y = sp.factor(sp.simplify((s - Dl) / 2 / z), extension=[sp.I, sp.sqrt(5)])
    print('x(z) =', x); print('y(z) =', y)
    print('K3 equation residual:', sp.simplify(x + y + z + 1 / (x * y * z ** 3) - L))
    A0 = sp.simplify(sp.limit(z * x, z, 0)); B0 = sp.simplify(sp.limit(z * y, z, 0))
    xi = sp.radsimp(sp.expand(-A0 ** 2 * B0))
    print('z = 0: A0 =', A0, ' B0 =', B0, '  xi_8 = -A0^2 B0 =', sp.expand(xi), '  1 - xi_8 =', sp.radsimp(1 - xi))

    # ---- the pushforward beta = (1/3)[xi_8]_2 + 3 sum_{i,j} [1 - r_j/rbar_i]_2  (Section 14.4)
    import itertools, math
    import mpmath as mp
    mp.mp.dps = 60

    def BW(a):
        a = mp.mpc(a); return mp.im(mp.polylog(2, a)) + mp.arg(1 - a) * mp.log(abs(a))

    def Dbeta(ei, e3, e5):
        I = ei * mp.mpc(0, 1); s3 = e3 * mp.sqrt(3); s5 = e5 * mp.sqrt(5)
        r = [s5 + (s3 + I) / 2, s5 + (-s3 + I) / 2]; rb = [s5 + (s3 - I) / 2, s5 + (-s3 - I) / 2]   # sqrt5 + 12th roots of 1
        return BW((4 - s5 * I) ** 3 / 8) / 3 + 3 * sum(BW(1 - rj / rbi) for rbi in rb for rj in r)

    sig = list(itertools.product([1, -1], repeat=3))
    vals = {s: Dbeta(*s) for s in sig}
    chars = {'-4': lambda e: e[0], '12': lambda e: e[1], '5': lambda e: e[2], '-3': lambda e: e[0] * e[1],
             '-20': lambda e: e[0] * e[2], '60': lambda e: e[1] * e[2], '-15': lambda e: e[0] * e[1] * e[2], '1': lambda e: 1}
    proj = {k: sum(f(s) * vals[s] for s in sig) / 8 for k, f in chars.items()}
    print('character components of D(beta):', {k: mp.nstr(v, 10) for k, v in proj.items()})
    L2 = sum(int(sp.kronecker_symbol(-20, a)) * mp.zeta(2, mp.mpf(a) / 20) for a in range(1, 21) if math.gcd(a, 20) == 1) / 400
    print('chi_-20 component / (sqrt20 L(2,chi_-20)) =', mp.nstr(proj['-20'] / (mp.sqrt(20) * L2), 50))
    zetaH2 = mp.zeta(2) * L2
    R2 = 3 * mp.mpf(20) ** 1.5 * zetaH2 / mp.pi ** 2          # covolume, #K_2 O_{Q(sqrt-5)} = 1
    print('D(Cor_{F/H} 3 beta) / R_2 =', mp.nstr(12 * proj['-20'] / R2, 50))
    # archimedean side: R(h1)(tau0), tau0 = i sqrt2
    from fractions import Fraction as Fr
    N = 60
    sg = lambda n, k: sum(t ** k for t in sp.divisors(n))
    E4 = [Fr(1)] + [Fr(240 * sg(n, 3)) for n in range(1, N)]; E6 = [Fr(1)] + [Fr(-504 * sg(n, 5)) for n in range(1, N)]
    gg = [Fr(1)] + [Fr(0)] * (N - 1)
    for n in range(1, N):
        g2 = [sum(gg[i] * gg[m - i] for i in range(m + 1)) for m in range(n)]
        gg[n] = -(sum(g2[m] * E4[n - m] for m in range(1, n)) + sum(gg[i] * gg[n - i] for i in range(1, n)) + g2[0] * E4[n]) / 2
    hh = [sum(E6[i] * gg[n - i] for i in range(n + 1)) for n in range(N)]
    y0 = mp.sqrt(2)
    R = mp.pi ** 2 / 90 * y0 ** 2 - 62 * mp.zeta(3) / (240 * mp.pi * y0) + sum(
        mp.mpf(int(hh[n])) / n ** 2 * (1 + 1 / (2 * mp.pi * n * y0)) * mp.e ** (-2 * mp.pi * n * y0) for n in range(1, N)) / 120
    print('D_chi(beta) / (Im(tau0) R(h1)(tau0)) =', mp.nstr(proj['-20'] / (y0 * R), 50))
