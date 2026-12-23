"""(17,6,72), thm:f72Clow and the remaining conditions (C1'), (C2'): checks, at 5<=p<hi,
 (1) a_0 == -q + (p/2)q^2 mod p^2 (Sun's conjecture for sum f_k/(k 8^k)), (2) a_1 == (5/4)H^(2)_{floor(p/3)} == (45/8)chi L mod p,
 and the double-sum form of a_1 mod p^2, (3) a_2 - a_1 == q^2/2 mod p; and at 11<=p<hi the conditions (C1'), (C2') and the
 third digit x_p == -q^3/3 of the logarithmic congruence.  Usage: python3 lower_digits.py hi"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conditions_fast import sums
from f72_DL_fast import primes
from math import comb
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 600
bad = {'thm1': 0, 'thm2': 0, 'thm2_double_sum': 0, 'thm3': 0, "C1'": 0, "C2'": 0, 'x_p': 0}
n = 0
for p in primes(5, hi):
    s = sums(p); q = s['q']; P2 = p * p; P3 = p ** 3; n += 1
    i = lambda z: pow(z, -1, p)
    if (s['A0'] - (-q + p * q * q * pow(2, -1, P2))) % P2: bad['thm1'] += 1
    H2 = sum(pow(k * k, -1, p) for k in range(1, p // 3 + 1)) % p
    if (s['A1'] - 5 * H2 * i(4)) % p: bad['thm2'] += 1
    if p < 200:
        H = [0]
        for k in range(1, p): H.append((H[-1] + pow(k, -1, P2)) % P2)
        tot = sum(sum(comb(r, t) ** 3 * (2 * H[r] - 3 * H[t]) for t in range(r + 1)) * pow(r * pow(8, r, P2), -1, P2) for r in range(1, p))
        if (s['A1'] + tot) % P2: bad['thm2_double_sum'] += 1
    if (s['A2'] - s['A1'] - q * q * i(2)) % p: bad['thm3'] += 1
    if p >= 11:
        x = ((s['A0'] + q - p * q * q * pow(2, -1, P3)) % P3) // P2
        y = ((s['A2'] - s['A1'] - q * q * pow(2, -1, P2)) % P2) // p
        a1, bKK, baK, baa, sg, B = [s[k] % p for k in ('A1', 'BKK', 'BaK', 'Baa', 'sig', 'B')]
        if (x + y + q ** 3 + 2 * a1 * q * i(3) + B * i(12) - bKK * i(3) - baK * i(3) + baa + sg * i(12)) % p: bad["C1'"] += 1
        if (2 * y + 2 * q ** 3 + 2 * a1 * q + 23 * B * i(24) + 2 * bKK - 4 * baK + 6 * baa) % p: bad["C2'"] += 1
        if (x + q ** 3 * i(3)) % p: bad['x_p'] += 1
print('primes 5<=p<%d: %d; failures: %s' % (hi, n, bad))
