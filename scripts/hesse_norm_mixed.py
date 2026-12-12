"""Norm-form search with mixed multiplicities (generalises hesse_norm.system_structured).

Since D | t R1^3 (W^3-27) (Prop. normform), write
    D  = c t F_e G1 G2^2 G3^3,   R1 = G1 G2 G3 L,
    108 M^2 + t N^2 = (4/c) H_e G1^2 G2 L^3,
and look for
    Psi = sqrt(108) M + i s N = kappa * eta * A1^2 * A2 * B^3,
with G1 = A1 A1~, G2 = A2 A2~, L = B B~ (in s, W = w0 - s^2) and eta eta~ = H_e.
The pure-cube case g1 = g2 = 0 is hesse_norm.system_structured.
As there, the polynomials in s are 'alternating': A(sqrt(-3) u) has real coefficients, and G3 is rational.
Variables: alternating coefficients of A1, A2, B; G3; c; kappa/i.  Only e in {2, 3} (eta = s +- m sqrt(-3), or 1).

Usage: python3 hesse_norm_mixed.py d [starts]      (enumerates every (e, g1, g2, g3, sign))
"""
import os, sys, time, itertools
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hesse_norm import w0_exact

s, W, I, r = sp.symbols('s W I r')
q = I * r / 6  # sqrt(-3)


def reduce_IR(ex):
    P_ = sp.Poly(sp.expand(ex), I, r)
    out = 0
    for (a_, b_), cf in P_.terms():
        out += cf * (-1) ** (a_ // 2) * 108 ** (b_ // 2) * I ** (a_ % 2) * r ** (b_ % 2)
    return sp.expand(out)


def split(ex):
    P_ = sp.Poly(reduce_IR(ex), I, r)
    return [P_.coeff_monomial(I ** a * r ** b) for a, b in [(0, 0), (1, 0), (0, 1), (1, 1)]]


def alt_poly(name, n):
    cs = list(sp.symbols(f'{name}0:{n}')) if n else []
    return s ** n + sum(cs[j] * q ** ((n - j) % 2) * s ** j for j in range(n)), cs


def system_mixed(d, e, g1, g2, g3, msign):
    k = int(os.environ.get('KOVER', (d - 3) // 8))
    w0 = w0_exact(d)
    l = k - g1 - g2 - g3
    assert l >= 0 and e + g1 + 2 * g2 + 3 * g3 == k
    A1, c1 = alt_poly('a', g1); A2, c2 = alt_poly('p', g2); B, cb = alt_poly('b', l)
    gg = list(sp.symbols(f'g0:{g3}'))
    G3w = W ** g3 + sum(x * W ** i for i, x in enumerate(gg))
    sub = {W: w0 - s ** 2}
    G3 = sp.expand(G3w.subs(sub))
    til = lambda P: sp.expand(P.subs(s, -s))
    G1 = sp.expand(A1 * til(A1)); G2 = sp.expand(A2 * til(A2)); L = sp.expand(B * til(B))
    Ws = w0 - s ** 2
    if e == 2:
        m = sp.sqrt(sp.Rational(3 - w0, 3)); assert m.is_rational
        eta = s + msign * m * q; Fe = sp.expand((W ** 2 + 3 * W + 9).subs(sub))
    elif e == 3:
        eta = sp.Integer(1); Fe = sp.expand((W ** 3 - 27).subs(sub))
    else:
        raise ValueError
    fix = os.environ.get('FIXCK') == '1'          # c = -1, kappa = -2 i msign (d = 19, 43, 67)
    c, kk = (sp.Integer(-1), sp.Integer(-2 * msign)) if fix else sp.symbols('cc kk')
    D = sp.expand(c * s ** 2 * Fe * G1 * G2 ** 2 * G3 ** 3)
    R1 = sp.expand(G1 * G2 * G3 * L)
    N = sp.expand(D - 3 * Ws * R1)
    Psi = sp.Poly(sp.expand(kk * I * eta * A1 ** 2 * A2 * B ** 3), s)
    eqs = []
    odd = sum(Psi.coeff_monomial(s ** j) * s ** j for j in range(1, Psi.degree() + 1, 2))
    for cf in sp.Poly(sp.expand(odd - I * s * N), s).all_coeffs():
        eqs += split(cf)
    for j in range(2 * k + 2, Psi.degree() + 1, 2):
        eqs += split(Psi.coeff_monomial(s ** j))
    eqs += split(Psi.coeff_monomial(s ** (2 * k)) - r)
    Dd = sp.Poly(sp.expand(D - Ws * R1), s)
    for j in range(2 * k, Dd.degree() + 1, 2):
        eqs += split(Dd.coeff_monomial(s ** j))
    eqs = [sp.expand(x) for x in eqs if sp.expand(x) != 0]
    vars_ = c1 + c2 + cb + gg + ([] if fix else [c, kk])
    degs = [g1 - j for j in range(g1)] + [g2 - j for j in range(g2)] + [l - j for j in range(l)] + [2 * (g3 - i) for i in range(g3)] + ([] if fix else [0, 0])
    pieces = dict(A1=A1, A2=A2, B=B, G3w=G3w, eta=eta, k=k, w0=w0)
    return eqs, vars_, degs, pieces


def numeric(d, e, g1, g2, g3, msign, starts, seed=1, tol=1e-13):
    eqs, vars_, degs, pieces = system_mixed(d, e, g1, g2, g3, msign)
    w0 = pieces['w0']
    if len(eqs) < len(vars_):
        return None
    rho = 0.6 * float(abs(w0)) ** 0.5
    scale = [rho ** dg for dg in degs]
    xs = sp.symbols(f'x0:{len(vars_)}')
    sub = {v: xs[i] * sp.Float(scale[i]) for i, v in enumerate(vars_)}
    neqs = []
    for eq in eqs:
        e2 = sp.expand(eq.subs(sub)); mx = max(abs(float(cf)) for cf in sp.Poly(e2, *xs).coeffs())
        neqs.append(e2 / mx)
    f = sp.lambdify([xs], neqs, 'numpy'); J = sp.lambdify([xs], sp.Matrix(neqs).jacobian(xs).tolist(), 'numpy')
    F = lambda x: np.array(f(x), dtype=float); Jf = lambda x: np.array(J(x), dtype=float)
    rng = np.random.default_rng(seed); best = np.inf
    for it in range(starts):
        x0 = rng.normal(size=len(xs)) * rng.choice([0.3, 1, 3])
        try:
            res = least_squares(F, x0, jac=Jf, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500)
        except Exception:
            continue
        cst = float(np.linalg.norm(res.fun)); best = min(best, cst)
        if cst < tol:
            return dict(zip([str(v) for v in vars_], res.x * np.array(scale))), cst, it
    return None, best, starts


def main():
    d = int(sys.argv[1]); starts = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    k = int(os.environ.get('KOVER', (d - 3) // 8))
    for e in (2, 3):
        for g3 in range(k // 3 + 1):
            for g2 in range(k // 2 + 1):
                g1 = k - e - 2 * g2 - 3 * g3
                if g1 < 0 or g1 + g2 + g3 > k:
                    continue
                for msign in ((1, -1) if e == 2 else (1,)):
                    t0 = time.time()
                    try:
                        out = numeric(d, e, g1, g2, g3, msign, starts)
                    except Exception as ex:
                        print(f'e={e} g=({g1},{g2},{g3}) sign={msign}: error {ex}', flush=True); continue
                    if out is None:
                        print(f'e={e} g=({g1},{g2},{g3}) sign={msign}: underdetermined', flush=True); continue
                    sol, cst, it = out
                    tag = 'HIT' if sol else 'miss'
                    print(f'e={e} g=({g1},{g2},{g3}) sign={msign}: {tag} |F|={cst:.2e} start {it} ({time.time()-t0:.0f}s)', flush=True)
                    if sol:
                        for kname, v in sol.items():
                            print(f'    {kname} = {v:.12f}', flush=True)


if __name__ == '__main__':
    main()
