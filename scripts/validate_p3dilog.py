"""Validate the fits of fit_p3dilog.json on held-out primes 1200 < p < PMAX."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p3dilog import *
def evalfit(i, coef, fit, pmin=1200, pmax=2600):
    fam, z, A, B, D = SERIES[i]; ok = bad = 0
    for p, ch, Sp, L in load(i):
        if p <= pmin or p > pmax: continue
        if any(Fr(c).denominator % p == 0 for c in list(coef.values()) + list(fit.values())): continue
        X = sum((Fr(c).numerator * pow(Fr(c).denominator, -1, p * p)) * qlog(int(n[1:]), 0, 1, 2, p)[0] for n, c in coef.items()) % (p * p)
        w = (Sp - A * ch * p - ch * p * p * X) % p ** 4
        y = ch * (w // p ** 3) % p
        val = 0
        for n, c in fit.items():
            c = Fr(c); cv = c.numerator * pow(c.denominator, -1, p)
            if n == 'L': f = ch * L % p
            elif n.startswith('Li2('):
                x = Fr(n[4:-1])
                if x.numerator % p == 0 or x.denominator % p == 0: f = 0
                else: f = li2(x, p)
            else:
                import re
                a, b = map(int, re.findall(r'q(\d+)', n)); f = qlog(a, 0, 1, 2, p)[0] * qlog(b, 0, 1, 2, p)[0] % p
            val += cv * f
        if val % p == y: ok += 1
        else: bad += 1
    return ok, bad
if __name__ == '__main__':
    res = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json')))
    for r in res:
        if 'fit' not in r: continue
        ok, bad = evalfit(r['i'], r['W'], r['fit'])
        r['heldout'] = f'{ok}/{ok+bad}'
        print(r['i'], r['fam'], r['z'], 'height', r['height'], 'held-out', r['heldout'], flush=True)
    json.dump(res, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json'), 'w'), indent=1)
