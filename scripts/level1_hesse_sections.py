"""Level 1, route (c): sections of the CM fibres as points on the Hesse cubic (notes, Section 14.7).

On the fibre x + y + z + 1/(x y z^3) = lambda put w = z(lambda - z).  An anti-invariant section of
the elliptic fibration z with no finite pole of x is the same thing as a polynomial a(z) with

        a(z)^3 + a~(z)^3 + w a(z) a~(z) = 1,      a~(z) = a(lambda - z),                    (H)

via x = -a^2/(z a~), y = -a~^2/(z a).  In s = z - lambda/2, t = s^2, w = w0 - t (w0 = lambda^2/4),
write a = E(t) + s M(t); then (H) is 2E^3 + 6 E t M^2 + (w0 - t)(E^2 - t M^2) = 1.

This script
 (1) eliminates the coefficients for deg a = 2, 3, 4 and prints the condition on w0
     (w0^3 = j/64): only j = 8000 (d = 8) and j = 54000 (d = 12) occur;
 (2) solves (H) exactly at d = 12 (w0 = 15 k/2, k = 2^(1/3));
 (3) evaluates beta = (1/3)[a(0)^3]_2 + 3 sum_{i,j} [1 - r~_i / r_j]_2 (r_j roots of a, r~ = lambda - r)
     under the 12 embeddings of Q(k, i, lambda), projects to the character chi_-15 and compares
     with sqrt(15) L(2, chi_-15) and with Im(tau0) R(h1)(tau0), tau0 = i sqrt3;
 (4) re-derives the d = 8 value with the same general formula, as a check;
 (5) computes c' = -(25/3) z A R(h1)(tau0) / (sqrt(1-z) L(2,chi)) from the exact identity.
Usage: python3 level1_hesse_sections.py   (about 5 s)
"""
import json, os
import mpmath as mp
import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
t, w0 = sp.symbols('t w0')


def system(n, w0v=w0):
    ae = sp.symbols(f'e0:{n // 2 + 1}'); ao = sp.symbols(f'o0:{(n + 1) // 2}')
    E = sum(c * t ** i for i, c in enumerate(ae)); M = sum(c * t ** i for i, c in enumerate(ao))
    eq = sp.expand(2 * E ** 3 + 6 * E * t * M ** 2 + (w0v - t) * (E ** 2 - t * M ** 2) - 1)
    return [c for c in sp.Poly(eq, t).all_coeffs() if c != 0], list(ae) + list(ao)


def BW(x):
    x = mp.mpc(x)
    return mp.im(mp.polylog(2, x)) + mp.arg(1 - x) * mp.log(abs(x))


def beta_D(coeffs_s, lam):
    """coeffs_s: coefficients of a(s), low -> high, s = z - lam/2.  Returns D(beta)."""
    a = lambda s: sum(c * s ** i for i, c in enumerate(coeffs_s))
    sr = mp.polyroots(list(reversed(coeffs_s)), maxsteps=200, extraprec=200)
    r = [s + lam / 2 for s in sr]; rt = [lam - x for x in r]
    p = a(-lam / 2) ** 3
    return BW(p) / 3 + 3 * sum(BW(1 - x / y) for x in rt for y in r)


def beta_D_general(Pc, Rc, lam):
    """Sections with a denominator: [P : P~ : R] on P^3 + P~^3 + w R P P~ = R^3, R even in s.
    Pc, Rc: coefficients of P(s), R(s) (low -> high).  Returns D(beta) with
    beta = (1/3)[(P(0)/R(0))^3] + 3( sum[(p-q)/p] - sum[(p-rho)/p] + sum[(q-rho)/q] ),
    p, q, rho the roots in z of P, P~, R."""
    P = lambda s: sum(c * s ** i for i, c in enumerate(Pc)); R = lambda s: sum(c * s ** i for i, c in enumerate(Rc))
    rz = lambda cs: [x + lam / 2 for x in mp.polyroots(list(reversed(cs)), maxsteps=200, extraprec=200)]
    p = rz(Pc); q = [lam - x for x in p]; rho = rz(Rc)
    pp = (P(-lam / 2) / R(-lam / 2)) ** 3
    return BW(pp) / 3 + 3 * (sum(BW((a - b) / a) for a in p for b in q) - sum(BW((a - r) / a) for a in p for r in rho)
                             + sum(BW((b - r) / b) for b in q for r in rho))


def beta_D_general_common(Pc, Rc, lam):
    """As beta_D_general, but allowing common roots of P, P~, R (terms [0]_2 = 0 are dropped)."""
    P = lambda s: sum(c * s ** i for i, c in enumerate(Pc)); R = lambda s: sum(c * s ** i for i, c in enumerate(Rc))
    def rz(cs):
        while len(cs) > 1 and abs(cs[-1]) == 0: cs = cs[:-1]
        k = 0
        while k < len(cs) and cs[k] == 0: k += 1          # exact roots s = 0
        rest = cs[k:]
        roots = [mp.mpc(0)] * k + (list(mp.polyroots(list(reversed(rest)), maxsteps=200, extraprec=200)) if len(rest) > 1 else [])
        return [x + lam / 2 for x in roots]
    p = rz(Pc); q = [lam - x for x in p]; rho = rz(Rc)
    B = lambda x: mp.mpf(0) if abs(x) < mp.mpf(10) ** -40 else BW(x)
    pp = (P(-lam / 2) / R(-lam / 2)) ** 3
    return BW(pp) / 3 + 3 * (sum(B((a - b) / a) for a in p for b in q) - sum(B((a - r) / a) for a in p for r in rho)
                             + sum(B((b - r) / b) for b in q for r in rho))


def Lchi(D):
    f = abs(D)
    return mp.fsum(int(sp.kronecker_symbol(D, a)) * mp.zeta(2, mp.mpf(a) / f) for a in range(1, f + 1)) / f ** 2


if __name__ == '__main__':
    mp.mp.dps = 60
    print('(1) conditions on w0 for polynomial sections of degree n:')
    for n in (2, 3, 4):
        eqs, vs = system(n)
        G = sp.groebner(eqs, *vs, w0, order='lex')
        print('   n =', n, ':', sp.factor(G.exprs[-1]))

    k = sp.symbols('k')
    eqs, vs = system(3, sp.Rational(15, 2) * k)
    G = sp.groebner(eqs + [k ** 3 - 2], *vs, k, order='lex')
    print('(2) d = 12 (w0 = 15k/2, k^3 = 2):', [sp.factor(g) for g in G.exprs])
    # solution: a(s) = k/4 - (i k^2/4) s - s^2/6 + (i k/18) s^3
    X = json.load(open(os.path.join(here, '..', 'data', 'level1_deltaX.json')))
    vals = []
    for m in range(3):
        kk = mp.cbrt(2) * mp.exp(2j * mp.pi * m / 3)
        for ii in (1j, -1j):
            for sg in (1, -1):
                lam = sg * mp.sqrt(30 * kk)
                Dv = beta_D([kk / 4, -ii * kk ** 2 / 4, -mp.mpf(1) / 6, ii * kk / 18], lam)
                chi = 1 if mp.im(ii * lam / kk ** 2) > 0 else -1      # i*lam/k^2 = +-sqrt(-15)
                vals.append((Dv, chi))
    Dchi = mp.fsum(c * v for v, c in vals) / 12
    L15 = Lchi(-15); R12 = mp.mpf(X['12']['X'])
    print('(3) d = 12: trivial part', mp.nstr(mp.fsum(v for v, _ in vals) / 12, 3),
          '  D_chi(beta)/(sqrt15 L(2,chi_-15)) =', mp.nstr(Dchi / (mp.sqrt(15) * L15), 45))
    print('    D(Cor 3beta)/(15^(3/2) L/2) =', mp.nstr(18 * Dchi / (mp.mpf(15) ** 1.5 * L15 / 2), 45))
    print('    D_chi(beta)/(Im(tau0) R(h1)(tau0)) =', mp.nstr(Dchi / (mp.sqrt(3) * R12), 45))

    # (4) d = 8 with the same formula: solve (H) at w0 = 5
    eqs, vs = system(2, sp.Integer(5))
    sol = [s for s in sp.solve(eqs, vs, dict=True)]
    s0 = sol[0]
    print('    d = 8 solution:', s0)
    e0, e1, o0 = [s0[v] for v in vs]
    cs = [e0, o0, e1]
    vals8 = []
    # embeddings of Q(i, sqrt5, sqrt3) acting on the coefficients and on lam = 2 sqrt5
    I, s5 = sp.I, sp.sqrt(5)
    for ei in (1, -1):
        for e5 in (1, -1):
            csn = [complex(sp.N(sp.sympify(c).subs(I, ei * I).subs(s5, e5 * s5), 60)) for c in cs]
            lam = 2 * e5 * mp.sqrt(5)
            Dv = beta_D([mp.mpc(c) for c in csn], lam)
            vals8.append((Dv, ei * e5))
    D8 = mp.fsum(c * v for v, c in vals8) / 4
    L20 = Lchi(-20)
    print('(4) d = 8 by the general formula: D_chi/(sqrt20 L(2,chi_-20)) =', mp.nstr(D8 / (mp.sqrt(20) * L20), 30),
          '  /(Im tau0 R) =', mp.nstr(D8 / (mp.sqrt(2) * mp.mpf(X['8']['X'])), 30))

    # (4b) d = 7: degree-1 section with denominator, P = -3/2 - s, R = -3/4 - s^2, lam = sqrt(-15)
    vals7 = [(beta_D_general([-mp.mpf(3) / 2, -1], [-mp.mpf(3) / 4, 0, -1], sg * 1j * mp.sqrt(15)), sg) for sg in (1, -1)]
    D7 = (vals7[0][0] - vals7[1][0]) / 2
    R7 = mp.mpf(X['7']['X'])
    print('(4b) d = 7: D_chi/(sqrt15 L(2,chi_-15)) =', mp.nstr(D7 / (mp.sqrt(15) * L15), 45),
          '  /(Im tau0 R) =', mp.nstr(D7 / (mp.sqrt(7) / 2 * R7), 45))
    print('     R(h1)((1+sqrt-7)/2) - sqrt105/112 L =', mp.nstr(R7 - mp.sqrt(105) / 112 * L15, 3))

    # (4c) d = 11: found by hesse_homotopy.c, (deg P, deg_w R) = (4, 2), integer coefficients:
    #      P = s (s^2 - 4 s + 7), R = s^2 (s^2 + 3) = (W + 5)(W + 8), w0 = -8, lam = 4 sqrt(-2).
    #      P, P~ and R share the root s = 0; the formula still applies with D(0) = 0.
    ss = sp.symbols('s')
    P11, R11p = ss * (ss ** 2 - 4 * ss + 7), ss ** 2 * (ss ** 2 + 3)
    print('(4c) d = 11: Hesse identity', sp.expand(P11 ** 3 + P11.subs(ss, -ss) ** 3 + (-8 - ss ** 2) * R11p * P11 * P11.subs(ss, -ss) - R11p ** 3))
    Pc = [mp.mpf(c) for c in reversed(sp.Poly(P11, ss).all_coeffs())]; Rc = [mp.mpf(c) for c in reversed(sp.Poly(R11p, ss).all_coeffs())]
    v11 = [beta_D_general_common(Pc, Rc, sg * 4j * mp.sqrt(2)) for sg in (1, -1)]
    D11 = (v11[0] - v11[1]) / 2; L8 = Lchi(-8); R11 = mp.mpf(X['11']['X'])
    print('     D_chi/(sqrt8 L(2,chi_-8)) =', mp.nstr(D11 / (mp.sqrt(8) * L8), 45),
          '  /(Im tau0 R) =', mp.nstr(D11 / (mp.sqrt(11) / 2 * R11), 45))
    print('     R(h1)((1+sqrt-11)/2) - 8 sqrt22/165 L(2,chi_-8) =', mp.nstr(R11 - 8 * mp.sqrt(22) / 165 * L8, 3))

    # (4d) d = 16: found by hesse_homotopy.c, (deg P, deg_w R) = (4, 1):
    #      P = -147/8 + 9 s^2 - s^4/2 + sqrt(-2) s (49/4 - 3 s^2/2),  R = W + 57,  w0 = 33/2, lam = sqrt(66).
    a2 = sp.sqrt(2) * sp.I
    P16 = -sp.Rational(147, 8) + 9 * ss ** 2 - ss ** 4 / 2 + a2 * ss * (sp.Rational(49, 4) - sp.Rational(3, 2) * ss ** 2)
    R16p = sp.Rational(33, 2) - ss ** 2 + 57
    print('(4d) d = 16: Hesse identity', sp.expand(P16 ** 3 + P16.subs(ss, -ss) ** 3 + (sp.Rational(33, 2) - ss ** 2) * R16p * P16 * P16.subs(ss, -ss) - R16p ** 3))
    v16 = []
    for ea in (1, -1):
        for el in (1, -1):
            Pc = [mp.mpc(sp.re(sp.N(c, 70)), ea * sp.im(sp.N(c, 70))) for c in reversed(sp.Poly(P16, ss).all_coeffs())]
            Rc = [mp.mpf(sp.N(c, 70)) for c in reversed(sp.Poly(R16p, ss).all_coeffs())]
            v16.append((beta_D_general(Pc, Rc, el * mp.sqrt(66)), ea * el))   # sqrt(-132) = sqrt(-2) sqrt(66)
    D16 = mp.fsum(c * v for v, c in v16) / 4; L132 = Lchi(-132); R16 = mp.mpf(X['16']['X'])
    print('     trivial part', mp.nstr(mp.fsum(v for v, _ in v16) / 4, 3),
          '  D_chi/(sqrt132 L(2,chi_-132)) =', mp.nstr(D16 / (mp.sqrt(132) * L132), 45),
          '  /(Im tau0 R) =', mp.nstr(D16 / (2 * R16), 45))
    print('     R(h1)(2i) - 11 sqrt33/160 L(2,chi_-132) =', mp.nstr(R16 - 11 * mp.sqrt(33) / 160 * L132, 3))

    # (4e) d = 19: found by hesse_homotopy.c, shape (5, 3), integer coefficients:
    #      P = s (s^2 + 3 s + 27)(s^2 + 9 s + 27),  R = (W^3 + 51 W^2 + 801 W + 3672) = -s^2 (s^4 + 21 s^2 + 81),
    #      w0 = -24, lam = 4 sqrt(-6).
    P19 = ss * (ss ** 2 + 3 * ss + 27) * (ss ** 2 + 9 * ss + 27)
    W19 = -24 - ss ** 2
    R19p = sp.expand(W19 ** 3 + 51 * W19 ** 2 + 801 * W19 + 3672)
    print('(4e) d = 19: Hesse identity', sp.expand(P19 ** 3 + P19.subs(ss, -ss) ** 3 + W19 * R19p * P19 * P19.subs(ss, -ss) - R19p ** 3))
    Pc = [mp.mpf(c) for c in reversed(sp.Poly(P19, ss).all_coeffs())]; Rc = [mp.mpf(c) for c in reversed(sp.Poly(R19p, ss).all_coeffs())]
    v19 = [beta_D_general_common(Pc, Rc, sg * 4j * mp.sqrt(6)) for sg in (1, -1)]
    D19 = (v19[0] - v19[1]) / 2; L24 = Lchi(-24); R19 = mp.mpf(X['19']['X'])
    print('     D_chi/(sqrt24 L(2,chi_-24)) =', mp.nstr(D19 / (mp.sqrt(24) * L24), 45),
          '  /(Im tau0 R) =', mp.nstr(D19 / (mp.sqrt(19) / 2 * R19), 45))
    print('     R(h1)((1+sqrt-19)/2) - 4 sqrt114/95 L(2,chi_-24) =', mp.nstr(R19 - 4 * mp.sqrt(114) / 95 * L24, 3))

    # (4f) d = 28: found by hesse_homotopy.c and msolve (exact over Q), shape (7,2), w0 = 255/4, lam = sqrt(255):
    #      E = 263169/128 - 14985/32 t + 139/8 t^2 - t^3/6,
    #      M = i (87723/64 - 1755/16 t + 9/4 t^2 - t^3/81),   R = W^2 + 156 W + 2439.
    tt = sp.symbols('t')
    E28 = sp.Rational(263169, 128) - sp.Rational(14985, 32) * tt + sp.Rational(139, 8) * tt ** 2 - tt ** 3 / 6
    M28 = sp.I * (sp.Rational(87723, 64) - sp.Rational(1755, 16) * tt + sp.Rational(9, 4) * tt ** 2 - tt ** 3 / 81)
    P28 = sp.expand(E28.subs(tt, ss ** 2) + ss * M28.subs(tt, ss ** 2))
    W28 = sp.Rational(255, 4) - ss ** 2
    R28 = sp.expand(W28 ** 2 + 156 * W28 + 2439)
    print('(4f) d = 28: Hesse identity', sp.expand(P28 ** 3 + P28.subs(ss, -ss) ** 3 + W28 * R28 * P28 * P28.subs(ss, -ss) - R28 ** 3))
    v28 = []
    for ea in (1, -1):
        for el in (1, -1):
            Pc = [mp.mpc(sp.re(sp.N(c, 70)), ea * sp.im(sp.N(c, 70))) for c in reversed(sp.Poly(P28, ss).all_coeffs())]
            Rc = [mp.mpf(sp.N(c, 70)) for c in reversed(sp.Poly(R28, ss).all_coeffs())]
            v28.append((beta_D_general(Pc, Rc, el * mp.sqrt(255)), ea * el))   # sqrt(-255) = i sqrt(255)
    D28 = mp.fsum(c * v for v, c in v28) / 4; L255 = Lchi(-255); R28v = mp.mpf(X['28']['X'])
    print('     trivial part', mp.nstr(mp.fsum(v for v, _ in v28) / 4, 3),
          '  D_chi/(sqrt255 L(2,chi_-255)) =', mp.nstr(D28 / (mp.sqrt(255) * L255), 45),
          '  /(Im tau0 R) =', mp.nstr(D28 / (mp.sqrt(7) * R28v), 45))
    print('     R(h1)(i sqrt7) / L(2,chi_-255) =', mp.identify(abs(D28) / (40 * mp.sqrt(7)) / L255, ['sqrt(255)', 'sqrt(7)', 'sqrt(1785)', 'sqrt(105)', 'sqrt(51)', 'sqrt(15)', 'sqrt(17)', 'sqrt(85)']))

    # (4g) d = 27: found by hesse_homotopy.c (plan mode), shape (7,4) with shared factor; a = 3^(1/3), w0 = -40 a:
    #      E = -79860 a t - 3608 t^2 - 12 a^2 t^3,   M = 336743 + 11979 a^2 t + 255 a t^2 + t^3,
    #      R = W^4 + 101 a W^3 + 3499 a^2 W^2 + 141381 W + 572040 a.
    aa = sp.symbols('a')
    E27 = -79860 * aa * tt - 3608 * tt ** 2 - 12 * aa ** 2 * tt ** 3
    M27 = 336743 + 11979 * aa ** 2 * tt + 255 * aa * tt ** 2 + tt ** 3
    P27 = sp.expand(E27.subs(tt, ss ** 2) + ss * M27.subs(tt, ss ** 2))
    W27 = -40 * aa - ss ** 2
    R27 = sp.expand(W27 ** 4 + 101 * aa * W27 ** 3 + 3499 * aa ** 2 * W27 ** 2 + 141381 * W27 + 572040 * aa)
    H27 = sp.expand(P27 ** 3 + P27.subs(ss, -ss) ** 3 + W27 * R27 * P27 * P27.subs(ss, -ss) - R27 ** 3)
    print('(4g) d = 27: Hesse identity mod a^3 - 3:', sp.rem(sp.Poly(H27, aa), sp.Poly(aa ** 3 - 3, aa)).as_expr() == 0)
    v27 = []
    for k in range(3):
        av = mp.cbrt(3) * mp.exp(2j * mp.pi * k / 3)
        for el in (1, -1):
            lam = el * mp.sqrt(-160 * av)
            Pc = [mp.mpc(complex(sp.Poly(P27, ss).coeff_monomial(ss ** i).subs(aa, sp.Float(0)) if False else 0)) for i in range(8)]
            Pc = [sp.lambdify(aa, sp.Poly(P27, ss).coeff_monomial(ss ** i), 'mpmath')(av) for i in range(8)]
            Rc = [sp.lambdify(aa, sp.Poly(R27, ss).coeff_monomial(ss ** i), 'mpmath')(av) for i in range(9)]
            chi = 1 if mp.im(av * lam / 2) > 0 else -1           # sqrt(-120) = a lam / 2
            v27.append((beta_D_general_common([mp.mpc(c) for c in Pc], [mp.mpc(c) for c in Rc], lam), chi))
    D27 = mp.fsum(c * v for v, c in v27) / 6; L120 = Lchi(-120); R27v = mp.mpf(X['27']['X'])
    print('     trivial part', mp.nstr(mp.fsum(v for v, _ in v27) / 6, 3),
          '  D_chi/(sqrt120 L(2,chi_-120)) =', mp.nstr(D27 / (mp.sqrt(120) * L120), 45),
          '  /(Im tau0 R) =', mp.nstr(D27 / (mp.sqrt(27) / 2 * R27v), 45))
    print('     R(h1)((1+sqrt-27)/2) / L(2,chi_-120) =', mp.identify(abs(D27) / (40 * mp.sqrt(27) / 2) / L120, ['sqrt(10)', 'sqrt(30)', 'sqrt(90)', 'sqrt(2)', 'sqrt(5)']))

    # (5) exact consequence at d = 12: R(h1)(i sqrt3) = (15/4) sqrt15 L / (40 sqrt3) = (3 sqrt5/32) L
    z, A = sp.Rational(4, 125), 11
    Lsym = sp.Symbol('L', positive=True)
    Rsym = 3 * sp.sqrt(5) / 32 * Lsym
    cprime = sp.simplify(-sp.Rational(25, 3) * z * A * Rsym / (sp.sqrt(1 - z) * Lsym))
    print('(5) R(h1)(i sqrt3) - 3 sqrt5/32 L(2,chi_-15) =', mp.nstr(R12 - 3 * mp.sqrt(5) / 32 * L15, 3),
          "   c' =", cprime, '(table: -5/8)')
