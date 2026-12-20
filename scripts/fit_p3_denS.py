"""Round 2 of the four-large-series thread: is S = primes of 6*den(z) enough for the p^3 fits of the series with k = Q?
Same model as scripts/fit_p3dilog.py (c L(3-p,chi) + finite dilogarithms of solutions of x + y = 1 in S-units + quadratic
form in q_l, l in S), but with S the primes of 6*den(z) only (not those of zAB below 50), and all solutions of the S-unit
equation with numerator and denominator below BOUND. Fit by LLL on the first NFIT primes >= 200, check on all others.
Usage: python3 scripts/fit_p3_denS.py [i ...]  (series numbers; default all series of data/anomalous/fit_p3dilog.json)"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from fit_p3log import qlog
from fit_p3dilog import sunits, li2
NFIT = int(os.environ.get('NFIT', '130')); BOUND = int(os.environ.get('BOUND', '20000'))
def rows_for(i, coef, S, X_s):
    fam, z, A, B, D = SERIES[i]
    out = []
    for p, ch, Sp, L in load(i):
        if p < 200: continue
        if any(Fr(c).denominator % p == 0 for c in coef.values()): continue
        if any(t % p == 0 for x in X_s for t in (x.numerator, x.denominator)): continue
        X = sum((Fr(c).numerator * pow(Fr(c).denominator, -1, p * p)) * qlog(int(n[1:]), 0, 1, 2, p)[0] for n, c in coef.items()) % (p * p)
        w = (Sp - A * ch * p - ch * p * p * X) % p ** 4
        if w % p ** 3: return None
        f = {'L': ch * L % p}
        for x in X_s: f[f'Li2({x})'] = li2(x, p)
        qs = {l: qlog(l, 0, 1, 2, p)[0] % p for l in S}
        for a in range(len(S)):
            for b in range(a, len(S)): f[f'q{S[a]}q{S[b]}'] = qs[S[a]] * qs[S[b]] % p
        out.append((p, ch * (w // p ** 3) % p, f))
    return out
def run(i, coef):
    fam, z, A, B, D = SERIES[i]
    S = sorted(set(sp.primefactors(6 * z.denominator)))
    X_s = sunits(S, BOUND)
    data = rows_for(i, coef, S, X_s)
    if data is None: return dict(i=i, status='mod p^3 fails')
    names = list(data[0][2])
    fitd, test = data[:NFIT], data[NFIT:]
    if len(names) >= len(fitd) - 10: return dict(i=i, status='too many features', nfeat=len(names))
    sol = lll_fit([(p, r) for p, r, _ in fitd], [[f[n] for _, _, f in fitd] for n in names])
    if not sol: return dict(i=i, fam=fam, z=str(z), S=S, nfeat=len(names), status='no sol')
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    co = {n: Fr(c, b[-1]) for n, c in zip(names, b[:-1]) if c}
    ok = sum(1 for p, r, f in test if (sum(c.numerator * pow(c.denominator, -1, p) * f[n] for n, c in co.items()) - r) % p == 0)
    return dict(i=i, fam=fam, z=str(z), S=S, nsol=len(X_s), nfeat=len(names), height=max(map(abs, b)),
                held=f'{ok}/{len(test)}', fit={n: str(c) for n, c in co.items()})
if __name__ == '__main__':
    recs = {r['i']: r for r in json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json')))}
    want = list(map(int, sys.argv[1:])) or sorted(recs)
    for i in want:
        r = run(i, recs[i]['W']); print(json.dumps(r), flush=True)
