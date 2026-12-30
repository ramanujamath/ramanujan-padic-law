"""Fits of the pieces normalised by the Legendre symbol (x/p) == x^((p-1)/2) of the middle term:
mid*(x/p), (lo/p)*(x/p), and s~_{(p-1)/2} itself, against fitpieces3's basis twisted by (x/p)."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0])
sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d2_four')
from common import primes, md, fq, Lm3, Li2
from fit_lll import fit
from pieces import split, SER
from fitpieces3 import basis as basis3

if __name__ == '__main__':
    for (z, A, B, W) in SER:
        x = int(1/(27*z))
        data = {'mid*(x/p)': [], 'lo/p*(x/p)': [], 's~_n': [], 's~_n*(x/p)': []}
        for p in primes(41, 1000):
            lo, mid, up, u, t = split(z, A, B, p, K=2)
            eps = 1 if pow(x % p, (p-1)//2, p) == 1 else -1
            b3 = basis3(p, x)
            bs = dict(b3); bs.update({'eps*'+k: eps*v % p for k, v in b3.items() if not k.startswith('Li2')})
            names = list(bs); vals = [bs[k] for k in names]
            n = (p-1)//2
            data['mid*(x/p)'].append((p, eps*mid % p, vals)); data['lo/p*(x/p)'].append((p, eps*(lo//p) % p, vals))
            data['s~_n'].append((p, t[n] % p, vals)); data['s~_n*(x/p)'].append((p, eps*t[n] % p, vals))
        print(z, 'basis size', len(names))
        for k, d in data.items():
            r = fit(d, names)
            ok = r is not None and max(max(abs(v.numerator), v.denominator) for v in r.values()) < 10**4
            print(z, k, r if ok else 'no relation of small height')
