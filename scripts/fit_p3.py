"""p^3 term for series whose p^2 term was fitted by fit_p2.py (data/anomalous/fit_p2.json).
With X_p := chi(p) (S_p - A chi(p) p)/p^2 mod p (lifted to the fitted rational combination of q_p(l), beta_k(p) computed mod p^2),
fit  chi(p)(S_p - A chi(p) p - chi(p) p^2 X~_p)/p^3 == c L(3-p,chi) chi(p) + kappa X_p^2 + mu X_p + nu   (mod p)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *

def fq2(l, p):  # Fermat quotient mod p^2
    return ((pow(l, p - 1, p ** 3) - 1) // p) % (p * p)
def beta2(k, p):  # unit-log coefficient mod p^2 using eps^{p^2-1} mod p^3
    x, y = fund_unit(k); M = p ** 3
    def mulq(a, b): return ((a[0] * b[0] + k * a[1] * b[1]) % M, (a[0] * b[1] + a[1] * b[0]) % M)
    r = (1, 0); b = (x % M, y % M); e = p * p - 1
    while e:
        if e & 1: r = mulq(r, b)
        b = mulq(b, b); e >>= 1
    return (r[1] // p) % (p * p)
def Xlift(coef, p, mod):
    tot = 0
    for n, c in coef.items():
        c = Fr(c); cv = c.numerator * pow(c.denominator, -1, mod) % mod
        f = fq2(int(n[1:]), p) if n[0] == 'q' else beta2(int(n[1:]), p)
        tot += cv * f
    return tot % mod
def fit3(d):
    i = d['i']; fam, z, A, B, D = SERIES[i]; coef = d['coef']
    rows = []; feats = {'L': [], 'X2': [], 'X': [], 'one': [], 'chiX2': []}
    for p, ch, S, L in load(i):
        if p < 50: continue
        if any((Fr(c).denominator % p == 0) for c in coef.values()): continue
        X = Xlift(coef, p, p * p)
        w = (S - A * ch * p - ch * p * p * X) % p ** 4
        if w % p ** 3: return dict(i=i, status=f'p^3 fails at {p}')
        r = ch * (w // p ** 3) % p
        rows.append((p, r)); x = X % p
        feats['L'].append(ch * L % p); feats['X2'].append(x * x % p); feats['X'].append(x); feats['one'].append(1); feats['chiX2'].append(ch * x * x % p)
    rows = rows[:200]
    for names in (['L', 'X2'], ['L', 'X2', 'X'], ['L', 'X2', 'X', 'one']):
        sol = lll_fit(rows, [feats[n][:len(rows)] for n in names])
        if sol:
            b = min(sol, key=lambda v: max(abs(x) for x in v))
            if max(abs(x) for x in b) < 10 ** 6:
                return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, W=coef, fit={n: str(Fr(c, b[-1])) for n, c in zip(names, b[:-1])})
    return dict(i=i, fam=fam, z=str(z), status='no p^3 fit')
if __name__ == '__main__':
    res = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p2.json')))
    out = []
    for d in res:
        st = d['status']
        if '/' not in st: continue
        a, b = st.split('/')
        if a != b: continue
        r = fit3(d); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3.json'), 'w'), indent=1)
