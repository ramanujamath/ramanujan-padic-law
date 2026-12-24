"""Eisenstein-side exponents of cor:P3threeD for the five (10,3,9) series with 3 | D_z, h(D_z) = 4, at the admissible
primes p < PMAX: p e_l(pred) = gamma_z S_z(p)[l] for l >= 5 prime to den(z) (ord_l W_z = 0 there).
Admissible: p >= 5 split in Q(sqrt D_z) and Q(sqrt -3), prime to num/den of z, P(z) = 1 - 40 z + 144 z^2 and B."""
import os, sys, json, runpy
from fractions import Fraction as Fr
from sympy import factorint, legendre_symbol, primerange
HERE = os.path.dirname(os.path.abspath(__file__))
CB = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD', 'closed_big.py'), run_name='lib')
SER = {'-1/108': (-84, 56, Fr(7)), '1/324': (-120, 80, Fr(-5)), '-1/2700': (-228, 1976, Fr(19)),
       '-1/24300': (-372, 22568, Fr(31)), '1/39204': (-408, 9520, Fr(-17, 2))}
def kron(D, p): return legendre_symbol(D % p, p)
def admissible(z, PMAX=100):
    D, B, g = SER[z]; zz = Fr(z); P = 1 - 40 * zz + 144 * zz * zz
    bad = set(factorint(abs(zz.numerator))) | set(factorint(zz.denominator)) | set(factorint(abs(P.numerator))) \
        | set(factorint(P.denominator)) | set(factorint(B))
    return [p for p in primerange(5, PMAX) if p not in bad and kron(D, p) == 1 and kron(-3, p) == 1]
def pred(z, p):
    D, B, g = SER[z]; S = CB['Closed'](z).S(p); den = set(factorint(Fr(z).denominator))
    return {l: g * v for l, v in S.items() if l >= 5 and l not in den}
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    out = {}
    for z in SER:
        ps = admissible(z, PMAX); out[z] = {}
        for p in ps:
            pr = pred(z, p); out[z][p] = {str(l): str(v) for l, v in sorted(pr.items())}
            print(z, p, {l: str(v) for l, v in sorted(pr.items())}, flush=True)
    json.dump(out, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'eis_exponents_padic.json'), 'w'), indent=1)
