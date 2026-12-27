"""Round 40 for (17,6,72) (E): prop:ea1 in sec/digits.tex.  q=q_p(8), q2=q_p(2), B=B_{p-3}, L=(1/p)log_p 8^(p-1).
 (1) a2 == -v0 + p(R_p - X - W) (mod p^2),  v0=sum_{k<=p-2}(-1)^k H_{k+1} f_k/(k+1);
 (2) a1 + v0 == -q^2/2 + p(9q2^3+(35/48)B) (mod p^2)  [equivalent to (e)];
 (3) a1 == (5/4)H2_{[p/3]} - (71/16)pB,  v0 == -L^2/2 - (5/4)H2_{[p/3]} - p((9/2)q2^3-(31/6)B) (mod p^2);
 (4) H3_{[p/3]} == -4B, H3_{[p/6]} == -30B (mod p).
Usage: python3 a1_mod_p2.py hi"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from f72_DL_fast import primes, bmod
hi = int(sys.argv[1]) if len(sys.argv) > 1 else 120
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
ok = [True] * 4; n = 0
for p in primes(17, hi):
    n += 1; Q = p * p; B = bmod(p); inv = lambda a: pow(a % Q, -1, Q)
    H = [0]; H2 = [0]
    for i in range(1, p): H.append((H[-1] + inv(i)) % Q); H2.append((H2[-1] + inv(i * i)) % Q)
    f = [sum(comb(k, b)**3 for b in range(k + 1)) for k in range(p)]
    F = [sum(comb(k, b)**3 * (H[k] - H[b]) for b in range(k + 1)) % Q for k in range(p)]
    a1 = sum(-(3 * F[r] - f[r] * H[r]) * inv(r * pow(8, r, Q)) for r in range(1, p)) % Q
    a2 = sum(f[r] * H[r - 1] * inv(r * pow(8, r, Q)) for r in range(1, p)) % Q
    v0 = sum((-1)**k * H[k + 1] * f[k] * inv(k + 1) for k in range(p - 1)) % Q
    Rp = sum((-1)**k * H[k + 1] * (3 * F[k] * inv(k + 1) - f[k] * inv((k + 1)**2)) for k in range(p - 1)) % p
    X = sum((-1)**k * H2[k] * f[k] * inv(k + 1) for k in range(p - 1)) % p
    W = sum((-1)**k * f[k] * inv((k + 1)**3) for k in range(p - 1)) % p
    ok[0] &= (a2 - (-v0 + p * (Rp - X - W))) % Q == 0
    q = Fr(pow(8, p - 1) - 1, p); q2 = Fr(pow(2, p - 1) - 1, p)
    ok[1] &= (a1 + v0 - md(-q * q / 2 + p * (9 * q2**3 + Fr(35, 48) * B), Q)) % Q == 0
    L = sum(Fr((-1)**(m - 1) * (p * q)**m, m) for m in range(1, 7)) / p
    H23 = sum(inv(i * i) for i in range(1, p // 3 + 1)) % Q
    ok[2] &= (a1 - H23 * md(Fr(5, 4), Q) + md(Fr(71, 16) * p * B, Q)) % Q == 0 and (v0 - md(-L * L / 2 - p * (Fr(9, 2) * q2**3 - Fr(31, 6) * B), Q) + H23 * md(Fr(5, 4), Q)) % Q == 0
    ok[3] &= (sum(pow(i, -3, p) for i in range(1, p // 3 + 1)) + 4 * B) % p == 0 and (sum(pow(i, -3, p) for i in range(1, p // 6 + 1)) + 30 * B) % p == 0
print('a1_mod_p2.py at %d primes 17<=p<%d: (1) %s (2) %s (3) %s (4) %s' % (n, hi, *ok))
