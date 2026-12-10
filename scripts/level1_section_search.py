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
