"""Rounds 7-8 for (17,6,72) (E): prop:afromI, thm:identityI and cor:aproved in sec/digits.tex.
B_n = sum_k C(n,k)C(n+k,k) sigma_k (sigma = second Franel solution), T(n,j) = C(n,j)^2 C(n+j,j)^2, D = H_{n+j}-2H_j+H_{n-j}.
(1) identity (I_n): B_n = sum_j T(n,j) (H2_j/4 - H_j D/2): exact for n<36, modulo 2^61-1 for n<hi.
(2) Gosper: G(m+1,x)-G(m,x) = (2m+1)T(m,x) symbolically (G = Gamma(m+x+1)^2/(Gamma(x+1)^4 Gamma(m-x)^2 (2x+1))),
    and the resulting formula sum_{m<n}(2m+1)B_m = sum_{j<n} G(n,j)(H2_j/4 - H_j u/2), u = H_{n+j}-2H_j+H_{n-1-j}-1/(2j+1), exact n<36.
(3) the steps modulo p of the proof of prop:afromI at 11<=p<200: middle term == 7B/12, the rest == R, R == 0.
(4) sigma_k = (1/4) sum_j (H2_j c(k,j) - H_j d/dx c(k,x)|_{x=j}), c(k,x) = C(k,x)^2 C(2x,k), exact k<20.
(5) the two certificates of thm:identityI symbolically (Franel certificate R for c; WZ certificate for continuous Strehl),
    and the constancy of the bilateral sum sum_j R(k,j+d)c(k,j+d)/(j+d) in d numerically for k<=4.
Usage: python3 apery_identity.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 200
Hc = {}
def H(n, e=1):
    if (n, e) not in Hc: Hc[(n, e)] = sum((Fr(1, i ** e) for i in range(1, n + 1)), Fr(0))
    return Hc[(n, e)]
M = 36
s = [Fr(0), Fr(1)]
for n in range(1, M): s.append(((7 * n * n + 7 * n + 2) * s[n] + 8 * n * n * s[n - 1]) / ((n + 1) ** 2))
B = [sum(comb(m, k) * comb(m + k, k) * s[k] for k in range(m + 1)) for m in range(M)]
T = lambda n, j: comb(n, j) ** 2 * comb(n + j, j) ** 2
ok1 = all(B[n] == sum(T(n, j) * (H(j, 2) / 4 - H(j) * (H(n + j) - 2 * H(j) + H(n - j)) / 2) for j in range(n + 1)) for n in range(M))
P = (1 << 61) - 1; iv = lambda z: pow(z % P, P - 2, P)
fa = [1] * (3 * hi + 3)
for i in range(1, len(fa)): fa[i] = fa[i - 1] * i % P
C = lambda n, k: fa[n] * iv(fa[k] * fa[n - k]) % P if 0 <= k <= n else 0
h = [0] * (2 * hi + 2); h2 = [0] * (2 * hi + 2)
for i in range(1, 2 * hi + 2): h[i] = (h[i - 1] + iv(i)) % P; h2[i] = (h2[i - 1] + iv(i * i)) % P
sm = [0, 1]
for n in range(1, hi): sm.append(((7 * n * n + 7 * n + 2) * sm[n] + 8 * n * n * sm[n - 1]) * iv((n + 1) ** 2) % P)
ok1m = all(sum(C(n, k) * C(n + k, k) % P * sm[k] for k in range(n + 1)) % P ==
           sum(pow(C(n, j) * C(n + j, j), 2, P) * ((h2[j] * iv(4) - h[j] * (h[n + j] - 2 * h[j] + h[n - j]) * iv(2)) % P) for j in range(n + 1)) % P for n in range(hi))
print('(1) (I_n) exact for n<%d: %s; modulo 2^61-1 for n<%d: %s' % (M, ok1, hi, ok1m))
m, x = sp.symbols('m x')
Gr1 = (m + x + 1) ** 2 / (2 * x + 1); Gr0 = (m - x) ** 2 / (2 * x + 1)   # G(m+1,x)/T(m,x), G(m,x)/T(m,x)
print('(2) Gosper: G(m+1,x)/T - G(m,x)/T =', sp.factor(Gr1 - Gr0))
Sf = lambda n: sum(Fr(n * n * comb(n - 1, j) ** 2 * comb(n + j, j) ** 2, 2 * j + 1) * (H(j, 2) / 4 - H(j) * (H(n + j) - 2 * H(j) + H(n - 1 - j) - Fr(1, 2 * j + 1)) / 2) for j in range(n))
print('    sum_{m<n}(2m+1)B_m formula, n<%d:' % M, all(sum((2 * mm + 1) * B[mm] for mm in range(n)) == Sf(n) for n in range(1, M)))
md = lambda z, p: z.numerator * pow(z.denominator, -1, p) % p
bad = [0, 0, 0]; cnt = 0
for p in primes(11, hi):
    cnt += 1; N = (p - 1) // 2; mid = Fr(0); rest = Fr(0); R = Fr(0)
    for j in range(p):
        G = Fr(p * p * comb(p - 1, j) ** 2 * comb(p + j, j) ** 2, 2 * j + 1) / p ** 2
        u = H(p + j) - 2 * H(j) + H(p - 1 - j) - Fr(1, 2 * j + 1)
        t = G * (H(j, 2) / 4 - H(j) * u / 2)
        if j == N: mid += t
        else: rest += t; R += H(j, 2) / (2 * (2 * j + 1)) + H(j) / (2 * j + 1) ** 2
    Bp = bmod(p)
    bad[0] += (md(mid, p) - 7 * Bp * pow(12, -1, p)) % p != 0; bad[1] += (md(rest, p) - md(R, p)) % p != 0; bad[2] += md(R, p) != 0
print('(3) at %d primes 11<=p<%d, failures of [middle==7B/12, rest==R, R==0]:' % (cnt, hi), bad)
def dc(k, j):
    if 2 * j >= k: return comb(k, j) ** 2 * comb(2 * j, k) * 2 * (H(k - j) - H(j) + H(2 * j) - H(2 * j - k))
    return Fr(comb(k, j) ** 2 * factorial(2 * j) * (-1) ** (k - 2 * j - 1) * factorial(k - 2 * j - 1) * 2, factorial(k))
rho = lambda k: sum(H(j, 2) * comb(k, j) ** 2 * comb(2 * j, k) - H(j) * dc(k, j) for j in range(k + 1)) / 4
print('(4) sigma_k = rho_k for k<20:', all(s[k] == rho(k) for k in range(20)))

k_, x_, n_ = sp.symbols('k x n'); Gm = sp.gamma
cf = lambda kk, xx: Gm(kk + 1) ** 2 / (Gm(xx + 1) ** 2 * Gm(kk - xx + 1) ** 2) * Gm(2 * xx + 1) / (Gm(kk + 1) * Gm(2 * xx - kk + 1))
Rf = lambda kk, xx: xx ** 2 * (2 * xx - kk) * (2 * xx - 3 * kk - 3) / (kk + 1 - xx) ** 2
cs = lambda e: sp.simplify(sp.combsimp(sp.gammasimp(e)))
lhs = (k_ + 1) ** 2 * cs(cf(k_ + 1, x_) / cf(k_, x_)) - (7 * k_ ** 2 + 7 * k_ + 2) - 8 * k_ ** 2 * cs(cf(k_ - 1, x_) / cf(k_, x_))
print('(5) Franel certificate:', sp.simplify(lhs - (Rf(k_, x_ + 1) * cs(cf(k_, x_ + 1) / cf(k_, x_)) - Rf(k_, x_))) == 0)
Tf = lambda nn, xx: Gm(nn + xx + 1) ** 2 / (Gm(xx + 1) ** 4 * Gm(nn - xx + 1) ** 2)
Kf = lambda nn, kk: Gm(nn + kk + 1) / (Gm(kk + 1) ** 2 * Gm(nn - kk + 1))
Ff = lambda nn, kk: Kf(nn, kk) * cf(kk, x_) / Tf(nn, x_)
Rw = lambda nn, kk: -(2 * kk / (nn + 1 - kk)) * (x_ - kk) ** 2 / (x_ + nn + 1) ** 2
a_ = cs(Ff(n_ + 1, k_) / Ff(n_, k_)); b_ = cs(Ff(n_, k_ + 1) / Ff(n_, k_))
print('    WZ certificate for Strehl at non-integer x:', sp.simplify(a_ - 1 - (Rw(n_, k_ + 1) * b_ - Rw(n_, k_))) == 0)
import mpmath as mpm
mpm.mp.dps = 30
cm = lambda k, x: mpm.rgamma(x + 1) ** 2 * mpm.rgamma(k - x + 1) ** 2 * mpm.gamma(k + 1) * mpm.gamma(2 * x + 1) * mpm.rgamma(2 * x - k + 1)
Rm = lambda k, x: x ** 2 * (2 * x - k) * (2 * x - 3 * k - 3) / (k + 1 - x) ** 2
for k in range(1, 5):
    vals = [mpm.nsum(lambda j: Rm(k, j + d) * cm(k, j + d) / (j + d), [-mpm.inf, mpm.inf]) for d in (mpm.mpf('0.1'), mpm.mpf('0.3'), mpm.mpf('-0.2'))]
    print('    bilateral sum, k=%d, delta=0.1,0.3,-0.2:' % k, [mpm.nstr(v, 12) for v in vals])
