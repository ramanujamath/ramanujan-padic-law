import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
sys.path.insert(0, __file__.rsplit('/', 2)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from modp_form import pieces
from fit_lll import fit

def basis(p):
    q2, q3 = fq(2, p, p), fq(3, p, p)
    L, chi = Lm3(p)
    return [1, q2, q3, q2*q2 % p, q3*q3 % p, q2*q3 % p, chi*L % p, Li2(-2, p)]
names = ['1', 'q2', 'q3', 'q2^2', 'q3^2', 'q2q3', 'chiL', 'Li2(-2)']
for (z, A, B) in [(Fr(-1, 54), 2, 7), (Fr(-1, 243), 26, 133)]:
    data = [[] for _ in range(6)]
    for p in primes(23, 260):
        if (A*B*z.numerator*z.denominator) % p == 0: continue
        T1, P = pieces(z, A, B, p)
        bs = basis(p)
        vals = [T1] + P + [sum(P) % p]
        for i, v in enumerate(vals): data[i].append((p, v, bs))
    for nm, d in zip(['T1', 'P1', 'P2', 'P3', 'P4', 'Yhat'], data):
        print(z, nm, fit(d, names))
