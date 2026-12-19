"""Lemma lem:interpL8: binomial interpolations of rho_n(v) mod v^3 for L8 and L9, and their certificates.
 L8: rho = 2 T^(1/2) - T^(0), T^(lam)_n = sum_k C°(n+v,k+lam v) Gam_{2lam}(2k)/Gam_lam(k)^2 * Gam_{2-2lam}(2n-2k)/Gam_{1-lam}(n-k)^2;
     also T^(lam) - rho = -(lam^2+(1-lam)^2) v^2 h_n with h independent of lam.
 L9: rho = sum_{3k<=n} (-1)^k 3^(n-3k) Gam_1(n)/(Gam_{1/3}(k)^3 (n-3k)!).
 Certificates (Zagier recurrence, normalization of lem:interp): L8 R = 2k^2(2kn-2n^2-n+1)/(k-n-1)^2, L9 R = 81k^3/(3k-n-1).
Usage: python3 scripts/interp_l8_l9.py [NMAX]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deformed_lucas_binomial import rho, gam, mul, inv
from fractions import Fraction as Fr
import sympy as sp

def L8(n, k, lam):
    num = mul(mul(gam(n, 1), gam(2 * k, 2 * lam)), gam(2 * (n - k), 2 * (1 - lam)))
    g = gam(k, lam); h = gam(n - k, 1 - lam)
    return mul(num, inv(mul(mul(mul(g, g), g), mul(mul(h, h), h))))
def L9(n, k, lam=Fr(1, 3)):
    g = gam(k, lam)
    return [Fr((-1)**k * 3**(n - 3 * k)) * x for x in mul(gam(n, 1), inv(mul(mul(g, g), mul(g, gam(n - 3 * k, 0)))))]
def T(f, n, lam, top=None):
    s = [Fr(0)] * 3
    for k in range((n if top is None else top) + 1):
        t = f(n, k, lam); s = [s[i] + t[i] for i in range(3)]
    return s
def certs():
    n, k = sp.symbols('n k'); out = []
    for F, (a, b, c), R in [(sp.binomial(n, k) * sp.binomial(2 * k, k) * sp.binomial(2 * n - 2 * k, n - k), (12, 4, 32),
                             2 * k**2 * (2 * k * n - 2 * n**2 - n + 1) / (k - n - 1)**2),
                            ((-1)**k * sp.Integer(3)**(n - 3 * k) * sp.factorial(n) / (sp.factorial(k)**3 * sp.factorial(n - 3 * k)), (9, 3, 27),
                             81 * k**3 / (3 * k - n - 1))]:
        r1 = sp.gammasimp(F.subs(n, n + 1) / F); rm = sp.gammasimp(F.subs(n, n - 1) / F); rk = sp.gammasimp(F.subs(k, k + 1) / F)
        e = (n + 1)**2 * r1 - (a * (n + 1)**2 - a * (n + 1) + b) + c * n**2 * rm - (R.subs(k, k + 1) * rk - R)
        out.append(sp.simplify(e) == 0)
    return out
def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    print('certificates (L8, L9):', certs())
    r8 = rho(12, 4, 32, N); r9 = rho(9, 3, 27, N)
    ok8 = all([2 * T(L8, n, Fr(1, 2))[i] - T(L8, n, Fr(0))[i] for i in range(3)] == r8[n] for n in range(N + 1))
    h = [T(L8, n, Fr(0))[2] - r8[n][2] for n in range(13)]
    okh = all(T(L8, n, l)[:2] == r8[n][:2] and T(L8, n, l)[2] - r8[n][2] == (l * l + (1 - l)**2) * h[n]
              for l in (Fr(0), Fr(1, 4), Fr(1, 3), Fr(1, 2), Fr(1), Fr(2)) for n in range(13))
    ok9 = all(T(L9, n, Fr(1, 3), n // 3) == r9[n] for n in range(N + 1))
    print('L8 interpolation n<=%d:' % N, ok8, '; lambda-structure n<=12:', okh)
    print('L9 interpolation n<=%d:' % N, ok9)
if __name__ == '__main__':
    main()
