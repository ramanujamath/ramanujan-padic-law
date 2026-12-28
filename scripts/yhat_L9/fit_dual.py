import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from math import comb
from dual import duals
from fit_lll import fit

def basis(p):
    q2, q3 = fq(2, p, p), fq(3, p, p)
    L, chi = Lm3(p)
    b0 = [1, q2, q3, q2*q2, q3*q3, q2*q3, L, Li2(-2, p)]
    return [x % p for x in b0] + [chi*x % p for x in b0]
n0 = ['1', 'q2', 'q3', 'q2^2', 'q3^2', 'q2q3', 'L', 'Li2(-2)']
names = n0 + ['chi*'+x for x in n0]
abc = (9, 3, 27)
for (z, A, B) in [(Fr(-1, 54), 2, 7), (Fr(-1, 243), 26, 133)]:
    D = {k: [] for k in ['Du0', 'Du1', 'Ds0', 'Ds1', 'st0', 'st1', 'up1']}
    for p in primes(29, 330):
        if (A*B*z.numerator*z.denominator) % p == 0: continue
        Du, Ds, T1, u, t = duals(abc, z, A, B, p)
        bs = basis(p)
        vals = {'Du0': Du % p, 'Du1': (Du // p) % p, 'Ds0': Ds % p, 'Ds1': (Ds // p) % p,
                'st0': t[p-1] % p, 'st1': (t[p-1] // p) % p, 'up1': (u[p-1] // p) % p}
        for k, v in vals.items(): D[k].append((p, v, bs))
    for k in D:
        print(z, k, fit(D[k], names))
