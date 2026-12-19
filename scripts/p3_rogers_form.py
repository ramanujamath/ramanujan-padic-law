"""Conjecture B in 'twisted Rogers' form, for the 30 rational-W series of data/anomalous/fit_p3dilog.json.
Test whether
   chi(p) (S_p - A chi(p) p exp(p X^_p/A)) / p^3  ==  c L(3-p,chi) chi(p) + sum_x d_x R_p(x)   (mod p)
with R_p(x) = Li2_p(x) + (1/2) lambda_p(x) lambda_p(1-x)   (a finite analogue of the Rogers dilogarithm,
lambda_p(+-prod l^e) = sum e q_p(l) mod p) and NO free quadratic form in Fermat quotients.
Variant 'plain': R_p(x) = Li2_p(x) (still no quadratic form).  Fit on 200<p<1200, check on 1200<p<2600.
Run: python3 -I scripts/p3_rogers_form.py [rogers|plain]"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p3dilog import *
from fractions import Fraction as Fr
MODE = sys.argv[1] if len(sys.argv) > 1 else 'rogers'
def fac(x, S):
    e = {}
    for n, sgn in ((abs(x.numerator), 1), (x.denominator, -1)):
        for l in S:
            while n % l == 0: n //= l; e[l] = e.get(l, 0) + sgn
    return e
def rows_for(r, S, X_s, pmin, pmax):
    i = r['i']; fam, z, A, B, D = SERIES[i]
    out = []
    for p, ch, Sp, L in load(i):
        if p <= pmin or p > pmax or A % p == 0: continue
        if any(Fr(v).denominator % p == 0 for v in r['W'].values()): continue
        M = p ** 4
        X = sum(Fr(v).numerator * pow(Fr(v).denominator, -1, p * p) * qlog(int(n[1:]), 0, 1, 2, p)[0] for n, v in r['W'].items()) % (p * p)
        y = p * X * pow(A, -1, M) % M
        tau = (1 + y + y * y * pow(2, -1, M) + y ** 3 * pow(6, -1, M)) % M
        w = (Sp - A * ch * p * tau) % M
        if w % p ** 3: return None
        qs = {l: qlog(l, 0, 1, 2, p)[0] % p for l in S}
        feats = [ch * L % p]
        for x in X_s:
            if any(t % p == 0 for t in (x.numerator, x.denominator)): feats.append(0); continue
            v = li2(x, p)
            if MODE == 'rogers':
                lx = sum(e * qs[l] for l, e in fac(x, S).items()); l1 = sum(e * qs[l] for l, e in fac(1 - x, S).items())
                v = (v + lx * l1 * pow(2, -1, p)) % p
            feats.append(v)
        out.append((p, ch * (w // p ** 3) % p, feats))
    return out
if __name__ == '__main__':
    res = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json')))
    summary = []
    for r in res:
        i = r['i']; fam, z, A, B, D = SERIES[i]
        S = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6))); S = [l for l in S if l <= 50]
        X_s = sunits(S)[:40]
        tr = rows_for(r, S, X_s, 200, 1200)
        names = ['L'] + [f'R({x})' for x in X_s]
        sol = lll_fit([(p, t) for p, t, f in tr], [[f[j] for p, t, f in tr] for j in range(len(names))])
        if not sol:
            summary.append(dict(i=i, fam=fam, z=str(z), status='no fit')); print(summary[-1], flush=True); continue
        b = min(sol, key=lambda v: max(abs(x) for x in v))
        coef = [Fr(c, b[-1]) for c in b[:-1]]
        te = rows_for(r, S, X_s, 1200, 2600); ok = 0; tot = 0
        for p, t, f in te:
            if any(c.denominator % p == 0 for c in coef): continue
            tot += 1; ok += (sum(c.numerator * pow(c.denominator, -1, p) * v for c, v in zip(coef, f)) - t) % p == 0
        summary.append(dict(i=i, fam=fam, z=str(z), height=max(map(abs, b)), heldout=f'{ok}/{tot}',
                            fit={n: str(c) for n, c in zip(names, coef) if c}))
        print(summary[-1], flush=True)
    json.dump(summary, open(os.path.join(ROOT, 'data', 'anomalous', 'outside', f'p3_{MODE}_form.json'), 'w'), indent=1)
