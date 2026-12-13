"""Rigorous verification of  F(x(t)) = (1 - c t^2) f(t)^2  for the eight C-families, by differential operators.

f = sum u_n t^n is annihilated by  L2 = theta^2 - t(a theta^2 + a theta + b) + c t^2 (theta+1)^2   (theta = t d/dt),
which is the recurrence (n+1)^2 u_{n+1} = (a n^2 + a n + b) u_n - c n^2 u_{n-1}.
v_n = C(2n,n) u_n satisfies (n+1)^3 v_{n+1} = 2(2n+1)(a n^2 + a n + b) v_n - 4c n(4n^2-1) v_{n-1}, i.e. F = sum v_n x^n is
annihilated by  L3 = theta_x^3 - 2x(2theta_x+1)(a theta_x^2 + a theta_x + b) + 4c x^2 (theta_x+1)(2theta_x+1)(2theta_x+3).

Claim: for every solution g of L2, the function w = (1 - c t^2) g^2 is annihilated by L3 pulled back along x = x(t).
We check this as an identity in the differential field: write g'' = P g' + Q g (from L2), express w, w', w'', w''' as
combinations of g^2, g g', g'^2, apply L3 (with theta_x = (x/x') d/dt) and check that all three coefficients vanish
identically as rational functions of t.  Since every g^2, g1 g2 is then a solution, and L3 has indicial equation
theta^3 = 0 at x = 0 (so its power-series solution is unique up to a constant), F(x(t)) = (1 - c t^2) f(t)^2 follows from the
constant terms (both equal 1)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from anomalous_catalogue import FAMILIES

t = sp.symbols('t')
G0, G1 = sp.symbols('G0 G1')        # g, g'

def check(a, b, c):
    # L2 in d/dt form: theta^2 = t^2 D^2 + t D
    # theta^2 g - t(a theta^2 g + a theta g + b g) + c t^2 (theta^2 + 2 theta + 1) g = 0
    # coefficient of D^2: t^2 (1 - a t + c t^2); of D: t(1 - a t + c t^2) - a t^2 + 2 c t^3 ... compute symbolically
    D2, D1, D0 = sp.symbols('D2 D1 D0')
    th1 = t * D1; th2 = t ** 2 * D2 + t * D1
    expr = th2 - t * (a * th2 + a * th1 + b * D0) + c * t ** 2 * (th2 + 2 * th1 + D0)
    cD2 = sp.expand(expr).coeff(D2); cD1 = sp.expand(expr).coeff(D1); cD0 = sp.expand(expr).coeff(D0)
    P = sp.together(-cD1 / cD2); Q = sp.together(-cD0 / cD2)       # g'' = P g' + Q g
    def d(e):  # derivative of an expression in t, G0, G1 using g'' = P g' + Q g
        return sp.diff(e, t) + sp.diff(e, G0) * G1 + sp.diff(e, G1) * (P * G1 + Q * G0)
    w = (1 - c * t ** 2) * G0 ** 2
    x = t * (1 - a * t + c * t ** 2) / (1 - c * t ** 2) ** 2
    xp = sp.diff(x, t)
    thx = lambda e: sp.together(x / xp * d(e))
    w1 = thx(w); w2 = thx(w1); w3 = thx(w2)
    L3w = (w3 - 2 * x * (2 * (a * w3 + a * w2 + b * w1) + (a * w2 + a * w1 + b * w))
           + 4 * c * x ** 2 * (4 * w3 + 12 * w2 + 11 * w1 + 3 * w))
    # (2θ+1)(aθ²+aθ+b) = 2aθ³+3aθ²+(a+2b)θ+b ; (θ+1)(2θ+1)(2θ+3) = 4θ³+12θ²+11θ+3
    L3w = (w3 - 2 * x * (2 * a * w3 + 3 * a * w2 + (a + 2 * b) * w1 + b * w)
           + 4 * c * x ** 2 * (4 * w3 + 12 * w2 + 11 * w1 + 3 * w))
    num = sp.numer(sp.together(L3w))
    num = sp.expand(num)
    coeffs = [sp.simplify(num.coeff(G0, 2).coeff(G1, 0)), sp.simplify(num.coeff(G0, 1).coeff(G1, 1)), sp.simplify(num.coeff(G1, 2))]
    return all(cf == 0 for cf in coeffs)

if __name__ == '__main__':
    allok = True
    for name, (kind, abc) in FAMILIES.items():
        if kind != 'cb': continue
        ok = check(*abc); allok &= ok
        print(f'{name:18s} L3(x(t)) annihilates (1-ct^2) g^2 for every solution g of L2:', ok)
    # symbolic a, b, c as well
    A, B, C = sp.symbols('a b c')
    print('generic (a,b,c):', check(A, B, C))
