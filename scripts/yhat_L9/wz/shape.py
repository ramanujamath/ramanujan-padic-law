"""Is D(s~) mod p^2 of first-order shape (exact Fermat quotients + p L) for the (10,3,9) series too?"""
import sys, math, flint
from core import *
def crt2(res, mods):
    N = math.prod(mods); x = 0
    for r, m in zip(res, mods):
        Nm = N//m; x += r*Nm*pow(Nm, -1, m)
    return x % N, N
def fit(rows, feats, K=None):
    mods = [m for m, _ in rows]; N = math.prod(mods); K = K or N
    cols = [crt2([f[i] % m for i, m in enumerate(mods)], mods)[0] for f in feats]
    Y = crt2([r % m for m, r in rows], mods)[0]
    w = cols + [(-Y) % N]; n = len(w)
    B = [[1 if i == j else 0 for j in range(n)] + [K*w[i]] for i in range(n)]; B.append([0]*n + [K*N])
    L = flint.fmpz_mat(B).lll()
    out = []
    for i in range(L.nrows()):
        row = [int(L[i, j]) for j in range(n+1)]
        if row[-1] == 0 and row[n-1] != 0: out.append(row[:n])
    return out
SER = {'L9 -1/54': (L9, Fr(-1, 54), 2, 7), 'L9 -1/243': (L9, Fr(-1, 243), 26, 133),
       '1039 -1/12': (F1039, Fr(-1, 12), 3, 8), '1039 -1/108': (F1039, Fr(-1, 108), 13, 56),
       '1039 -1/2700': (F1039, Fr(-1, 2700), 253, 1976), '1039 -1/24300': (F1039, Fr(-1, 24300), 2239, 22568),
       '1039 1/324': (F1039, Fr(1, 324), 13, 80), '1039 1/54': (F1039, Fr(1, 54), 1, 5)}
def feats_for(p, ls):
    L, chi = Lm3(p); P2 = p*p
    f = {}
    for l in ls: f['chi qt%d' % l] = chi*qt(l, p, P2) % P2
    f['p chiL'] = p*chi*L % P2; f['p L'] = p*L % P2
    for i, l in enumerate(ls):
        for l2 in ls[i:]: f['p chi q%dq%d' % (l, l2)] = p*chi*fq(l, p, p)*fq(l2, p, p) % P2
    for t in [-2, -3, -4, 4, Fr(1, 4)]:
        f['p chi Li2(%s)' % t] = p*chi*Li2(t, p) % P2
    return f
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    for name, (abc, z, A, B) in SER.items():
        a, b, c = abc
        ls = sorted(set(l for l in (2, 3, 5) if (z.numerator*z.denominator*c) % l == 0))
        rows = []; F = {}
        for p in primes(29, PMAX):
            if (A*B*z.numerator*z.denominator*6*c*(a*a-4*c)) % p == 0: continue
            P2 = p*p; w = weights(p, 2); u, t = zag(abc, p, P2)
            rows.append((P2, Dsum(t, z, A, B, c, p, w, P2)))
            for k, v in feats_for(p, ls).items(): F.setdefault(k, []).append(v)
        # first-order shape: only chi qt_l and p chi L, p L
        for label, keys in [('first-order', [k for k in F if k.startswith('chi qt') or k in ('p chiL', 'p L')]), ('full', list(F))]:
            nf = min(len(rows), 45)
            sol = fit(rows[:nf], [F[k][:nf] for k in keys])
            if not sol:
                print(name, label, 'no relation'); continue
            v = min(sol, key=lambda r: max(abs(x) for x in r)); den = v[-1]
            coef = {k: Fr(cf, den) for k, cf in zip(keys, v[:-1]) if cf}
            def good(i, m, r):
                try: return (sum(md(cf, m)*F[k][i] for k, cf in coef.items()) - r) % m == 0
                except ValueError: return False
            ok = sum(1 for i, (m, r) in enumerate(rows) if good(i, m, r))
            print(name, label, coef, f'{ok}/{len(rows)}', flush=True)
