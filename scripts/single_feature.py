"""For a series with p^2 residue r_p, find single features X(p) (Fermat quotient q_p(l), l prime < LMAX, or unit-log
beta_k(p), k squarefree < KMAX) with r_p == c X(p) for a fixed rational c, using zeros of r_p as a sieve."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
def ratio_const(rows, X):
    pairs = [(p, r * pow(x, -1, p) % p) for (p, r), x in zip(rows, X) if x % p]
    if len(pairs) < 60: return None
    half = pairs[:40]; M = math.prod(p for p, _ in half)
    c = ratrec(int(crt([p for p, _ in half], [v for _, v in half])[0]), M)
    if c is None: return None
    return c if all(c.denominator % p == 0 or (c.numerator * pow(c.denominator, -1, p)) % p == v for p, v in pairs) else None
def search(i, LMAX=20000, KMAX=3000):
    rows = [(p, r) for p, r in p2_rows(i) if p > 50]
    zeros = [p for p, r in rows if r % p == 0]
    out = []
    for l in sp.primerange(2, LMAX):
        if any(fq(l, p) != 0 for p in zeros): continue
        c = ratio_const(rows, [fq(l, p) for p, _ in rows])
        if c: out.append(('q', l, c))
    for k in range(2, KMAX):
        if not all(e == 1 for e in sp.factorint(k).values()): continue
        if any(beta(k, p) != 0 for p in zeros if k % p): continue
        c = ratio_const(rows, [beta(k, p) if k % p else 0 for p, _ in rows])
        if c: out.append(('b', k, c))
    return zeros, out
if __name__ == '__main__':
    for i in map(int, sys.argv[1:]):
        z, o = search(i)
        print(i, SERIES[i][:2], 'zeros', z, '->', o, flush=True)
