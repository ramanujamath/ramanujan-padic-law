"""(N1), (N2) and u_{p-1} mod p^2 for 6A, (10,3,9), L5, L9."""
import sys
from common import *
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
for name, abc in FAM.items():
    a, b, c = abc
    ok1 = ok2 = 0; n = 0; up = []
    for p in primes(7, PMAX):
        if c % p == 0 or (a * a - 4 * c) % p == 0: continue
        u, t = exact_seqs(abc, p + 1)
        L, chi = Lm3(p)
        # s_{p-1}/p = binom(2p-2,p-1) s~_{p-1} / p ; p^2 s_p = binom(2p,p) p^2 s~_p
        n1 = md(Fr(comb(2 * p - 2, p - 1), p) * t[p - 1], p)
        n2 = md(comb(2 * p, p) * p * p * t[p], p ** 3)
        up.append((p, md(u[p - 1], p * p), md(u[p] , p**3)))
        if name in ('1039', 'L9'):
            ok1 += n1 == (-chi * L * pow(2, -1, p)) % p
            ok2 += n2 == (chi + md(Fr(b, 2), p ** 3) * p * p * L) % p ** 3
        else:
            ok1 += n1 == 0
            ok2 += n2 == 1
        n += 1
    print(name, 'N1', ok1, '/', n, ' N2', ok2, '/', n)
