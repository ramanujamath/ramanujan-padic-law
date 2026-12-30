import sys
from core import *
from shape import fit
from t1first import leg
def pieces(p):
    h = (p-1)//2; k = kappa(p, p); x = md(Fr(2, 33), p)
    V = [0, 0, 0]
    for j in range(h+1):
        V[j % 3] += (5+21*j)*comb(h, j)*pow(x, j, p)*k[j]
    return [v % p for v in V]
def feats(p):
    L, chi = Lm3(p); e = leg(11, p)
    base = {'q2': fq(2, p, p), 'q3': fq(3, p, p), 'q11': fq(11, p, p), '1': 1, 'L': L}
    f = {}
    for nm, v in base.items():
        for tw, t in [('', 1), ('chi ', chi), ('e11 ', e), ('chi e11 ', chi*e)]:
            f[tw+nm] = v*t % p
    return f
if __name__ == '__main__':
    ps = [p for p in primes(17, 500) if p != 11]
    P = {p: pieces(p) for p in ps}
    F = {p: feats(p) for p in ps}
    keys = list(F[ps[0]])
    for lab, rof in [('j=0', lambda p: 0), ('j=p', lambda p: p % 3), ('j=-p', lambda p: (-p) % 3), ('total', None)]:
        rows = [(p, (sum(P[p]) if rof is None else P[p][rof(p)]) % p) for p in ps]
        nf = 60
        sol = fit(rows[:nf], [[F[p][k] for p, _ in rows[:nf]] for k in keys])
        if not sol: print(lab, 'none'); continue
        v = min(sol, key=lambda r: max(abs(x) for x in r)); den = v[-1]
        coef = {k: Fr(c, den) for k, c in zip(keys, v[:-1]) if c}
        def good(p, r):
            try: return (sum(md(c, p)*F[p][k] for k, c in coef.items()) - r) % p == 0
            except ValueError: return False
        print(lab, coef if max(abs(x) for x in v) < 10**5 else 'large', sum(good(p, r) for p, r in rows), '/', len(rows), flush=True)
