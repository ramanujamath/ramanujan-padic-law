"""As fitpieces.py, with the basis twisted by chi_{-3}, chi_{-4}, chi_{12} and with E_{p-3}."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0])
sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fit_lll import fit
from pieces import split, SER
from fitpieces import lucasq
from fractions import Fraction as Fr

def Ep3(p):
    # E_{p-3} == sum_{k<p/4} 1/k^2 * (-16)?: use exact relation  sum_{k=1}^{floor(p/4)} 1/k^2 == (-1)^{(p-1)/2}4E_{p-3} mod p
    s = sum(pow(k*k, -1, p) for k in range(1, p//4+1)) % p
    return s * pow(4*(1 if p % 4 == 1 else -1), -1, p) % p

def basis(p, x):
    L, chi = Lm3(p)
    c4 = 1 if p % 4 == 1 else -1
    c12 = chi*c4
    q2, q3 = fq(2, p, p), fq(3, p, p)
    core = {'1': 1, 'q2': q2, 'q3': q3, 'LQx': lucasq(x-2, p), 'LQ3x': lucasq(3*x-2, p)}
    B = {}
    for tw, c in (('', 1), ('c3', chi), ('c4', c4), ('c12', c12)):
        for k, v in core.items():
            B[tw+k] = c*v % p
    B['chiL'] = chi*L % p
    B['E'] = Ep3(p); B['c3E'] = chi*Ep3(p) % p
    B['q2^2'] = q2*q2 % p; B['q3^2'] = q3*q3 % p; B['q2q3'] = q2*q3 % p; B['Li2(-2)'] = Li2(-2, p)
    return B

if __name__ == '__main__':
    for (z, A, B, W) in SER:
        x = int(1/(27*z))
        data = {'lo/p': [], 'mid': [], 'up': [], 'lo/p+mid': []}
        for p in primes(23, 700):
            if p in (13, 17, 19, 31, 37): continue
            lo, mid, up, u, t = split(z, A, B, p, K=2)
            bs = basis(p, x); names = list(bs); vals = [bs[k] for k in names]
            data['lo/p'].append((p, (lo//p) % p, vals)); data['mid'].append((p, mid % p, vals))
            data['up'].append((p, up % p, vals)); data['lo/p+mid'].append((p, ((lo//p)+mid) % p, vals))
        for k, d in data.items():
            r = fit(d, names)
            ok = r is not None and max(max(abs(v.numerator), v.denominator) for v in r.values()) < 10**4
            print(z, k, r if ok else 'no relation of small height')
