"""Exact verification of the transformations for the three non-C anomalous families.

Each identity has the form  F_X(X(t)) = m(t) F_G(W(t))  with X, W rational, m^2 rational, F_X, F_G the holomorphic
solutions (constant term 1) of operators of Almkvist-Zudilin type (a, b, c, d):
   L = th^3 - x (2th+1)(a th^2 + a th + b) + x^2 (th+1)(c (th+1)^2 + d),   th = x d/dx.
(For a C-family with Zagier triple (a', b', c') the coefficients C(2n,n)u_n give (a,b,c,d) = (2a', 2b', 16c', -4c').)

Method (as in prove_pullbacks.py): work in the differential field Q(t)(S, y0, y1, y2) with S^2 = m(t)^2, y_i = th_w^i y,
d/dt y_i = (W'/W) y_{i+1}, and th_w^3 y eliminated through L_G.  We check that L_X, written in t through
th_x = (X / X'(t)) d/dt, annihilates S y0 identically.  Then S ker(L_G o W) lies in ker(L_X o X); L_X has indicial
polynomial th^3 at 0 and X(t) = c1 t + O(t^2), W(t) = c2 t + O(t^2) with c1 c2 != 0, so the holomorphic solutions with
constant term 1 agree, which gives the identity of power series in t.  A control with a perturbed multiplier must fail."""
import sys
import sympy as sp

t, S, y0, y1, y2 = sp.symbols('t S y0 y1 y2')

def op_coeffs(a, b, c, d):
    # L = sum_k (P_k) th^k with P_k polynomials in the variable
    v = sp.symbols('v')
    P = {3: 1 - 2 * a * v + c * v ** 2, 2: -3 * a * v + 3 * c * v ** 2, 1: -(a + 2 * b) * v + (3 * c + d) * v ** 2,
         0: -b * v + (c + d) * v ** 2}
    return v, P

def check(X, G, Xt, Wt, m2):
    vG, PG = op_coeffs(*G); vX, PX = op_coeffs(*X)
    PGt = {k: sp.together(p.subs(vG, Wt)) for k, p in PG.items()}
    y3 = sp.together(-(PGt[2] * y2 + PGt[1] * y1 + PGt[0] * y0) / PGt[3])
    lw = sp.together(sp.diff(Wt, t) / Wt)
    dm2 = sp.diff(m2, t)
    def d(e):
        return sp.together(sp.diff(e, t) + sp.diff(e, S) * dm2 / (2 * S)
                           + lw * (sp.diff(e, y0) * y1 + sp.diff(e, y1) * y2 + sp.diff(e, y2) * y3))
    ratio = sp.together(Xt / sp.diff(Xt, t))
    f = [S * y0]
    for _ in range(3): f.append(sp.together(ratio * d(f[-1])))
    expr = sum(PX[k].subs(vX, Xt) * f[k] for k in range(4))
    num = sp.expand(sp.numer(sp.together(expr)))
    num = sp.Poly(num, S)
    red = 0
    for (k,), cf in zip(num.monoms(), num.coeffs()):
        red += cf * (m2 ** (k // 2)) * S ** (k % 2)
    red = sp.expand(sp.numer(sp.together(red)))
    return red == 0

C_L5 = (22, 6, -16, 4); C_L9 = (18, 6, 432, -108)
IDENTITIES = [
    # name, X family, G family, X(T), W(T), m(T)^2
    ('Franel4 <- L5', (6, 2, -64, 4), C_L5, t * (1 - t) / 4, t * (1 - t) ** 2 / (4 * (1 + t) ** 2), 1 / (1 + t) ** 2),
    ('AZ(14,6,192,-12) <- L9', (14, 6, 192, -12), C_L9, t * (1 - t) / 4, -t * (1 - t) ** 2 / (4 * (1 - 3 * t) ** 2),
     1 / (1 - 3 * t) ** 2),
    ('Franel4 <- hypergeometric s=1/4', (6, 2, -64, 4), (128, 24, 0, 0), 2 * t * (1 - 6 * t) / (1 + 64 * t ** 2),
     2 * t * (1 - 6 * t) ** 5 / ((1 + 44 * t) ** 4 * (1 + 64 * t ** 2)), (1 + 64 * t ** 2) / (1 + 44 * t) ** 2),
    ('Cooper7 <- hypergeometric s=1/6', (13, 4, -27, 3), (864, 120, 0, 0), 2 * t * (1 - 13 * t) / (1 + 27 * t ** 2),
     2 * t * (1 - 13 * t) ** 7 / ((1 + 27 * t ** 2) * (1 + 464 * t + 3403 * t ** 2) ** 3),
     (1 + 27 * t ** 2) / (1 + 464 * t + 3403 * t ** 2)),
]
EXTRA = sys.argv[1:]
if __name__ == '__main__':
    for name, X, G, Xt, Wt, m2 in IDENTITIES:
        print(f'{name:34s} X = {sp.factor(Xt)},  W = {sp.factor(Wt)},  m^2 = {sp.factor(m2)}:', check(X, G, Xt, Wt, m2), flush=True)
    name, X, G, Xt, Wt, m2 = IDENTITIES[0]
    print('control (multiplier 1/(1+2t)):', check(X, G, Xt, Wt, 1 / (1 + 2 * t) ** 2))
