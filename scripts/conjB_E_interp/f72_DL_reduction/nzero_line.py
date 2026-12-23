"""Round 9 for (17,6,72) (E): prop:Nzero in sec/digits.tex.
(1) Psi_p(x) = sum_{r<p} x/(x-r) 8^{-r} rho6A_r(-x) has Taylor coefficients 1, a_0, a_2-a_1, b_KK-b_aK+b_aa up to x^3 (exact, p=11,13).
(2) Psi_p(x) == exp(-(x/p) log_p 8^{p-1}) + (7/12) p B x^2 + (1/4) B x^3, in x mod p^3, x^2 mod p^2, x^3 mod p, at 11<=p<hi
    (this is (b),(c),(d) of obs:f72Cclosed).
(3) the two congruences reported for G.-S. Mao's preprints, at 11<=p<hi:
    sum_{0<k<p} f_k/(k 8^k) == 3q - (3/2)p q^2 + p^2 q^3 (q=q_p(2), = (b)), sum_{0<k<p} f_{k-1}/(k 8^{k-1}) == -p^2 B_{p-3}, both mod p^3.
Usage: python3 nzero_line.py hi"""
import os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from base import *
from conditions_fast import sums as fsums
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
def rho6A(R):
    """unsigned 6A (Franel) Frobenius coefficients rho_r(w) as series in w mod w^4, r<R"""
    y = [ONE]; ym1 = [Fr(0)] * K
    for r_ in range(1, R):
        x = lin(r_, 1); x1 = lin(r_ - 1, 1); t = sc(7, mul(x, x1)); t[0] += 2
        prev2 = y[r_ - 2] if r_ >= 2 else ym1
        y.append(mul(add(mul(t, y[r_ - 1]), sc(8, mul(mul(x1, x1), prev2))), inv(mul(x, x))))
    return y
from conditions_fast import sums
for p in (11, 13):
    y = rho6A(p); Psi = [Fr(0)] * K; Psi[0] = Fr(1)
    for r_ in range(1, p):
        yr = [c * (-1) ** i for i, c in enumerate(y[r_])]            # rho_r(-x)
        ker = [Fr(0)] + [-Fr(1, r_ ** i) for i in range(1, K)]      # x/(x-r) = -sum_{i>=1} x^i/r^i
        Psi = add(Psi, sc(Fr(1, 8 ** r_), mul(ker, yr)))
    s = sums(p); P = p ** 4; md = lambda z: z.numerator * pow(z.denominator, -1, P) % P
    print('(1) p=%d Taylor coefficients of Psi = [1, a0, a2-a1, bKK-baK+baa] mod p^4:' % p,
          [md(Psi[0]) == 1, md(Psi[1]) == s['A0'], md(Psi[2]) == (s['A2'] - s['A1']) % P, md(Psi[3]) == (s['BKK'] - s['BaK'] + s['Baa']) % P])
bad = [0, 0, 0]; badm = [0, 0]; n = 0
for p in primes(11, hi):
    n += 1; s = sums(p); P = p ** 4; I = lambda z: pow(z % P, -1, P); B = s['B']; q = s['q']
    L = (q - p * q * q * I(2) + p * p * q ** 3 * I(3)) % P                     # (1/p) log_p 8^{p-1} mod p^3
    e1 = -L; e2 = L * L * I(2); e3 = -L ** 3 * I(6)
    bad[0] += (s['A0'] - e1) % p ** 3 != 0
    bad[1] += (s['A2'] - s['A1'] - e2 - 7 * p * B * I(12)) % p ** 2 != 0
    bad[2] += (s['BKK'] - s['BaK'] + s['Baa'] - e3 - B * I(4)) % p != 0
    Q = p ** 3; IQ = lambda z: pow(z % Q, -1, Q)
    f = [1, 2]
    for m in range(1, p - 1): f.append(((7 * m * m + 7 * m + 2) * f[m] + 8 * m * m * f[m - 1]) * IQ((m + 1) ** 2) % Q)
    q2 = (pow(2, p - 1, p ** 4) - 1) // p
    badm[0] += (sum(f[k] * IQ(k * pow(8, k, Q)) for k in range(1, p)) - 3 * q2 + 3 * p * q2 * q2 * IQ(2) - p * p * q2 ** 3) % Q != 0
    badm[1] += (sum(f[k - 1] * IQ(k * pow(8, k - 1, Q)) for k in range(1, p)) + p * p * B) % Q != 0
print('(2) at %d primes 11<=p<%d, failures of the x, x^2, x^3 coefficients:' % (n, hi), bad)
print('(3) failures of the two congruences of Mao:', badm)
