"""Round 10 for (17,6,72) (E): rem:f72droute in sec/digits.tex.
(1) interpolation form of (d): b_KK-b_aK+b_aa == -sum_{0<M<p} M^{-3} (O_0(M) - M O_1(M) + M^2 O_2(M)) mod p, where
    O_j(M) = [Y^j](8^{-M} M! rho^{(17,6,72)}_M(Y)/(1+Y)_M) - [j=0]   (p = 11..23, exact)
(2) deformed Apery-Franel transform: sum_k C(n+u,k+u)C(n+k+2u,k+u) rho6A_k(u) * Gamma(1+u)^2/Gamma(1+2u) - A_n(u) = O(u^3),
    with A_n(u) the Apery Frobenius coefficients; the u^3 coefficient is printed (nonzero).
(3) Strehl's identity with all indices shifted by u: sum_k C(n+u,k+u)C(n+k+2u,k+u)C(k+u,j+u)^2 C(2j+2u,k+u) = C(n+u,j+u)^2 C(n+j+2u,j+u)^2 (numerically)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from base import *
from conditions_fast import sums
from math import factorial
import mpmath as mp
md = lambda z, p: z.numerator * pow(z.denominator, -1, p) % p
for p in (11, 13, 17, 19, 23):
    r = rseq(17, 6, 72, p, 1); tot = Fr(0)
    for M in range(1, p):
        poch = ONE
        for i in range(1, M + 1): poch = mul(poch, lin(i, 1))
        Om = sc(Fr(factorial(M), 8 ** M), mul(mul(r[M], inv(beta(M, 1))), inv(poch))); Om[0] -= 1
        tot += Fr(1, M ** 3) * (Om[0] - M * Om[1] + M * M * Om[2])
    s = sums(p); print('(1) p=%d interpolation form of (d):' % p, (md(-tot, p) - (s['BKK'] - s['BaK'] + s['Baa'])) % p == 0)
mp.mp.dps = 60
Gm = mp.gamma; rg = mp.rgamma
bc = lambda a, b: Gm(a + 1) * rg(b + 1) * rg(a - b + 1)
def rho(Kk, u):
    y = [mp.mpf(1)]
    for rr in range(1, Kk + 1):
        x = rr + u; x1 = rr - 1 + u; prev2 = y[rr - 2] if rr >= 2 else 0
        y.append(((7 * x * x1 + 2) * y[rr - 1] + 8 * x1 * x1 * prev2) / (x * x))
    return y
def apery(N, u):
    A = [mp.mpf(1)]
    for n in range(1, N + 1):
        x = n + u; x1 = n - 1 + u; prev2 = A[n - 2] if n >= 2 else 0
        A.append(((2 * x - 1) * (17 * x * x1 + 5) * A[n - 1] - x1 ** 3 * prev2) / x ** 3)
    return A
def taylor(f, deg=3):
    hs = [mp.mpf(10) ** -12 * t for t in range(1, deg + 2)]
    return mp.lu_solve(mp.matrix([[h ** i for i in range(deg + 1)] for h in hs]), mp.matrix([f(h) for h in hs]))
for n in range(1, 5):
    c = taylor(lambda u: mp.fsum(bc(n + u, k + u) * bc(n + k + 2 * u, k + u) * rho(n, u)[k] for k in range(n + 1)) * Gm(1 + u) ** 2 / Gm(1 + 2 * u) - apery(n, u)[n])
    print('(2) n=%d Taylor coefficients u^0..u^3:' % n, [mp.nstr(c[i], 5) for i in range(4)])
u = mp.mpf('0.13')
err = max(abs(mp.fsum(bc(n + u, k + u) * bc(n + k + 2 * u, k + u) * bc(k + u, j + u) ** 2 * bc(2 * j + 2 * u, k + u) for k in range(-3, n + 4)) - bc(n + u, j + u) ** 2 * bc(n + j + 2 * u, j + u) ** 2) for n in range(1, 5) for j in range(0, n + 1))
print('(3) shifted Strehl, u=0.13, n<=4: max error', mp.nstr(err, 5))
