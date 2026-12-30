"""Positive control (mid+up == chi*qW/(4cz) mod p) and fits of lo/p, mid with finite dilogarithms."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0])
sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fit_lll import fit
from pieces import split, SER
from fitpieces import lucasq
from fractions import Fraction as Fr

ARGS = [Fr(-2), Fr(3), Fr(-3), Fr(1, 3), Fr(-1, 2), Fr(1, 4), Fr(-8), Fr(9), Fr(-9), Fr(4), Fr(2, 3), Fr(-1, 3), Fr(1, 9), Fr(3, 4), Fr(-1, 8), Fr(13), Fr(4, 13)]

def basis(p, x):
    L, chi = Lm3(p)
    q = {l: fq(l, p, p) for l in (2, 3, 13)}
    B = {'1': 1, 'chi': chi, 'chiL': chi*L % p, 'q2': q[2], 'q3': q[3], 'c3q2': chi*q[2] % p, 'c3q3': chi*q[3] % p,
         'q2^2': q[2]**2 % p, 'q3^2': q[3]**2 % p, 'q2q3': q[2]*q[3] % p, 'LQx': lucasq(x-2, p), 'c3LQx': chi*lucasq(x-2, p) % p}
    if x == -9:
        B.update({'q13': q[13], 'q13^2': q[13]**2 % p, 'q2q13': q[2]*q[13] % p, 'q3q13': q[3]*q[13] % p})
    for a in ARGS:
        if a.numerator % p and a.denominator % p:
            B['Li2(%s)' % a] = Li2(a, p)
    return B

if __name__ == '__main__':
    for (z, A, B, W) in SER:
        x = int(1/(27*z))
        data = {'ctrl mid+up': [], 'lo/p': [], 'mid': [], 'lo/p+mid': []}
        for p in primes(41, 1000):
            lo, mid, up, u, t = split(z, A, B, p, K=2)
            bs = basis(p, x); names = list(bs); vals = [bs[k] for k in names]
            data['ctrl mid+up'].append((p, (mid+up) % p, vals))
            data['lo/p'].append((p, (lo//p) % p, vals)); data['mid'].append((p, mid % p, vals))
            data['lo/p+mid'].append((p, ((lo//p)+mid) % p, vals))
        print(z, 'basis size', len(names), 'primes', len(data['mid']))
        for k, d in data.items():
            r = fit(d, names)
            ok = r is not None and max(max(abs(v.numerator), v.denominator) for v in r.values()) < 10**4
            print(z, k, r if ok else 'no relation of small height')
