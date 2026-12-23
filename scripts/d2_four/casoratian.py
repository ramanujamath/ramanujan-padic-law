"""u~_{p-1} modulo p^3 from the Casoratian and (N1), (N2):
6A, L5: u_{p-1} == c^{p-1};  (10,3,9), L9: u_{p-1} == chi c^{p-1} (1 + (b/2) chi p^2 L)  (mod p^3)."""
import sys
from common import *
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
for name, abc in FAM.items():
    a, b, c = abc; ok = n = 0
    for p in primes(7, PMAX):
        if c % p == 0 or (a * a - 4 * c) % p == 0: continue
        u, t = exact_seqs(abc, p)
        L, chi = Lm3(p)
        M = p ** 3
        val = md(u[p - 1], M)
        if name in ('6A', 'L5'):
            pred = pow(c, p - 1, M)
        else:
            pred = chi * pow(c, p - 1, M) * (1 + md(Fr(b, 2), M) * chi * p * p * L) % M
        ok += val == pred % M; n += 1
    print(name, ok, '/', n)
