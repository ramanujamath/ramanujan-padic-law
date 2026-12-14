"""Rigorous verification of the pull-back identities  F_C(s w/Q(w)) = sqrt(Q(w)) F_good(w).

L3 (C-family, coefficients C(2n,n) u_n, Zagier (a,b,c)):
   theta_x^3 - 2x(2theta_x+1)(a theta_x^2 + a theta_x + b) + 4c x^2 (theta_x+1)(2theta_x+1)(2theta_x+3)
L_AZ (good family (A,B,C,D)):  theta^3 - w(2theta+1)(A theta^2 + A theta + B) + w^2 (theta+1)(C (theta+1)^2 + D)
We work in the differential field Q(w)(S, y0, y1, y2) with S^2 = Q, S' = Q'/(2S), y0' = y1, y1' = y2 and y2' given by L_AZ.
We check that L3, written in w via theta_x = (x / x'(w)) d/dw, annihilates S*y0 identically.  Then, as in Theorem 3.1:
L_AZ has a 3-dimensional solution space, S*ker(L_AZ) lies in ker(L3 pulled back), L3 has indicial polynomial theta^3 at 0
and x(w) = s w + O(w^2), so the unique holomorphic solutions with constant term 1 agree."""
import sys, os
import sympy as sp

w, S, y0, y1, y2 = sp.symbols('w S y0 y1 y2')

def check(abc, ABCD, Q, s):
    a, b, c = abc; A, B, C, D = ABCD
    # L_AZ in d/dw form: theta = w D
    D1, D2, D3, D0 = sp.symbols('D1 D2 D3 D0')
    th = {0: D0, 1: w * D1, 2: w ** 2 * D2 + w * D1, 3: w ** 3 * D3 + 3 * w ** 2 * D2 + w * D1}
    def poly_th(coeffs):  # sum coeffs[k] theta^k
        return sum(cf * th[k] for k, cf in enumerate(coeffs))
    # (2θ+1)(Aθ²+Aθ+B) = 2Aθ³ + 3Aθ² + (A+2B)θ + B ; (θ+1)(C(θ+1)²+D) = Cθ³+3Cθ²+(3C+D)θ+(C+D)
    LAZ = th[3] - w * poly_th([B, A + 2 * B, 3 * A, 2 * A]) + w ** 2 * poly_th([C + D, 3 * C + D, 3 * C, C])
    LAZ = sp.expand(LAZ)
    c3 = LAZ.coeff(D3); c2 = LAZ.coeff(D2); c1 = LAZ.coeff(D1); c0 = LAZ.coeff(D0)
    y3 = sp.together(-(c2 * y2 + c1 * y1 + c0 * y0) / c3)
    dQ = sp.diff(Q, w)
    def d(e):
        return (sp.diff(e, w) + sp.diff(e, S) * dQ / (2 * S) + sp.diff(e, y0) * y1 + sp.diff(e, y1) * y2
                + sp.diff(e, y2) * y3)
    x = s * w / Q; xp = sp.diff(x, w)
    thx = lambda e: sp.together(x / xp * d(e))
    f0 = S * y0; f1 = thx(f0); f2 = thx(f1); f3 = thx(f2)
    L3 = (f3 - 2 * x * (2 * a * f3 + 3 * a * f2 + (a + 2 * b) * f1 + b * f0)
          + 4 * c * x ** 2 * (4 * f3 + 12 * f2 + 11 * f1 + 3 * f0))
    num = sp.numer(sp.together(L3))
    num = sp.expand(num)
    # reduce S^2 -> Q
    num = sp.Poly(num, S)
    red = 0
    for (k,), cf in zip(num.monoms(), num.coeffs()):
        red += cf * (Q ** (k // 2)) * S ** (k % 2)
    red = sp.expand(red)
    return all(sp.expand(red.coeff(S, e).coeff(v)) == 0 for e in (0, 1) for v in (y0, y1, y2)) and \
           sp.expand(red.subs({y0: 0, y1: 0, y2: 0})) == 0

PAIRS = [
    ('6A <- Apery', (7, 2, -8), (17, 5, 1, 0), (1 - w) ** 2, 1),
    ('(10,3,9) <- Apery', (10, 3, 9), (17, 5, 1, 0), (1 + w) ** 2, 1),
    ('(10,3,9) <- (7,3,81,0)', (10, 3, 9), (7, 3, 81, 0), (1 - 9 * w) ** 2, -1),
    ('L5 <- (11,5,125,0)', (11, 3, -1), (11, 5, 125, 0), 1 - 22 * w + 125 * w ** 2, -1),
    ('L8 <- (12,4,16,0)', (12, 4, 32), (12, 4, 16, 0), (1 + 4 * w) ** 2, 1),
    ('(17,6,72) <- Domb', (17, 6, 72), (10, 4, 64, 0), (1 + 8 * w) ** 2, 1),
    ('(17,6,72) <- (7,3,81,0)', (17, 6, 72), (7, 3, 81, 0), (1 + 9 * w) ** 2, 1),
    ('(17,6,72) <- Apery', (17, 6, 72), (17, 5, 1, 0), 1 - 34 * w + w ** 2, -1),
    ('L9 <- (9,3,-27,0)', (9, 3, 27), (9, 3, -27, 0), 1 - 18 * w - 27 * w ** 2, -1),
    ('Leg32 <- (16,8,256,0)', (32, 12, 256), (16, 8, 256, 0), (1 + 16 * w) ** 2, 1),
]
if __name__ == '__main__':
    for name, abc, ABCD, Q, s in PAIRS:
        print(f'{name:28s} x = {s}*w/({sp.factor(Q)}),  multiplier sqrt(Q):', check(abc, ABCD, Q, s), flush=True)
    # negative control
    print('control (wrong Q):', check((7, 2, -8), (17, 5, 1, 0), (1 + w) ** 2, 1))
