"""Checks for cor:rholeg ((rho) for Leg32 and Leg54), agent-M round 22.
(a) rho_n(v) = sum_k C(n+v,k+v)^o lam^{n-k} g_k(v) mod v^3 for n <= 20 (Leg54: lam=27, g_k(v)=(-1)^k G_3(3k)/G_1(k)^3;
    Leg32: lam=16, g_k(v)=(-1)^k G_2(2k)^2/G_1(k)^4).
(b) Exponents of the gauged connection D M D^{-1} + (theta D) D^{-1}, D = diag(1,1,(1-lam x)/x), at 0, 1/lam, infinity
    (exponent = eigenvalue of -Res(M dx/x) at a finite point, of M(infinity) at infinity; calibrated on L9: {0,0,3/2}).
(c) (L1_v) prime by prime, 1 <= m <= 6 < p, 7 <= p < 60.
(d) Kedlaya-Tuitman shape: (1-lam x)^{(m-1)p+1} Phi_0j mod p^m has degree <= (m-1)p+1+(3p-1)/2, m = 3,4, p = 5,7,11.
Usage: python3 scripts/leg_rho_proof.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from deformed_lucas_binomial import rho, mul, inv, gam, binom_g, prod, V
from l1v_primewise import check
from h1_frobenius import frob
from rho_all_degrees import polmul, md
def gL54(k): return [(-1)**k * x for x in mul(gam(3*k, 3), inv(prod([gam(k, 1)]*3)))]
def gL32(k): return [(-1)**k * x for x in mul(prod([gam(2*k, 2)]*2), inv(prod([gam(k, 1)]*4)))]
FAMS = {'Leg54': ((54, 21, 729), 108, 27, gL54), 'Leg32': ((32, 12, 256), 64, 16, gL32)}
x, t = sp.symbols('x t')
for name, (tr, lam, lb, g) in FAMS.items():
    r = rho(*tr, 20); ok = True
    for n in range(21):
        T = [Fr(0)] * V
        for k in range(n + 1):
            term = mul(binom_g(n, 1, k, 1), g(k)); T = [T[i] + lb**(n - k) * term[i] for i in range(V)]
        ok &= T == r[n]
    print(name, '(a) deformed binomial transform, n <= 20:', ok)
    a, b, c = tr
    P = sp.Poly(sp.expand(t**3 - 2*x*(2*t+1)*(a*t**2+a*t+b) + 4*c*x**2*(t+1)*(2*t+1)*(2*t+3)), t)
    a3, a2, a1, a0 = [P.coeff_monomial(t**k) for k in (3, 2, 1, 0)]
    M = sp.Matrix([[0, 1, 0], [0, 0, 1], [-a0/a3, -a1/a3, -a2/a3]])
    Dg = sp.diag(1, 1, (1 - lam*x)/x)
    Mp = sp.simplify(Dg*M*Dg.inv() + (x*sp.diff(Dg, x))*Dg.inv())
    z = sp.Rational(1, lam)
    e1 = (-(x - z)*Mp/x).applyfunc(lambda e: sp.limit(sp.simplify(e), x, z)).eigenvals()
    e0 = (-Mp).applyfunc(lambda e: sp.limit(e, x, 0)).eigenvals()
    ei = Mp.applyfunc(lambda e: sp.limit(e, x, sp.oo)).eigenvals()
    simple = all(sp.limit(sp.simplify((x - z)**2*e/x), x, z) == 0 for e in Mp)
    print(name, '(b) simple pole at 1/lam:', simple, '| exponents 0:', e0, '1/lam:', e1, 'inf:', ei)
    bad = [(p, check(*tr, p)) for p in sp.primerange(7, 60) if check(*tr, p)]
    print(name, '(c) (L1_v), m <= 6, 7 <= p < 60, failures:', bad)
    for p in (5, 7, 11):
        MM = 11*p; Phi, G, F = frob(a, b, c, p, MM); res = []
        for m in (3, 4):
            Pm = p**m; K = (m - 1)*p + 1; bound = K + (3*p - 1)//2; La = [1]
            for _ in range(K): La = polmul(La, [1, -lam], MM, Pm)
            for j in range(3):
                q = polmul([md(y, Pm) for y in Phi[0][j]], La, MM, Pm)
                res.append(max([n for n in range(MM) if q[n]] or [-1]) <= bound)
        print(name, f'(d) K-T shape at p={p}:', all(res), flush=True)
