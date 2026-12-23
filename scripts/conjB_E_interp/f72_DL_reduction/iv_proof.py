"""Round 13 for (17,6,72) (E): lem:Tj, lem:halfH, prop:ivproved in sec/digits.tex (congruence (iv) of cor:dfour)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
from fractions import Fraction as Fr
from math import comb, factorial
H2q = lambda n: sum(Fr(1, m * m) for m in range(1, n + 1))
print('Strehl form f_k = sum_j C(k,j)^2 C(2j,k), k<40:', all(sum(comb(k, j) ** 3 for j in range(k + 1)) == sum(comb(k, j) ** 2 * comb(2 * j, k) for j in range(k + 1)) for k in range(40)))
print('lem:Tj exact, j<=14:', all(sum((-1) ** i * comb(j, i) * comb(j + i, i) * H2q(j + i) / Fr(j + i + 1) for i in range(j + 1)) == 2 * (-1) ** j * H2q(j) * Fr(factorial(j) ** 2, factorial(2 * j + 1)) for j in range(15)))
ok = True
for p in primes(11, 400):
    I = lambda z: pow(z % p, -1, p); n = (p - 1) // 2; B = bmod(p) % p
    H = [0] * p; H2 = [0] * p
    for k in range(1, p): H[k] = (H[k - 1] + I(k)) % p; H2[k] = (H2[k - 1] + I(k * k)) % p
    f = [sum(comb(k, j) ** 3 for j in range(k + 1)) % p for k in range(p)]
    iv = sum((-1) ** k * H2[k] * f[k] * I(k + 1) for k in range(p - 1)) % p
    S = sum(H2[j] * I(2 * j + 1) for j in range(n)) % p
    A = sum(H[m] * I(m * m) for m in range(1, n + 1)) % p
    E = sum(H[2 * t] * I(t * t) for t in range(1, n + 1)) % p
    X = sum((-1) ** k * H[k] * I(k * k) for k in range(1, p)) % p
    ok &= (iv - 4 * B - 2 * S) % p == 0 and (A + B * I(2)) % p == 0 and (E - 3 * B * I(2)) % p == 0 and (X + B * I(4)) % p == 0
    ok &= (S - (-E + A * I(2))) % p == 0 and (iv - B * I(2)) % p == 0
print('(iv) == 4B + 2S, the half-range sums, and (iv) == B/2 at all primes 11<=p<400:', ok)
