"""p^3 term with finite dilogarithms.  For a series with p^2 term X_p = sum a_l q_p(l) (rational W), fit
   chi(p)(S_p - A chi(p) p - chi(p) p^2 X^_p)/p^3  ==  c L(3-p,chi) chi(p) + sum_x d_x Li2_p(x) + sum e_{lm} q_l q_m   (mod p)
where Li2_p(x) = sum_{k=1}^{p-1} x^k / k^2 (mod p), x running over S-units with 1-x an S-unit, S = primes | 6 z A B."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from fit_p3log import qlog
def smooth(n, S):
    for l in S:
        while n % l == 0: n //= l
    return n == 1
def sunits(S, bound=400):
    nums = [n for n in range(1, bound + 1) if smooth(n, S)]
    xs = set()
    for a in nums:
        for b in nums:
            if math.gcd(a, b) != 1: continue
            for s in (1, -1):
                x = Fr(s * a, b)
                if x in (0, 1): continue
                y = 1 - x
                if smooth(abs(y.numerator), S) and smooth(y.denominator, S): xs.add(x)
    # reduce by the six-fold symmetry x, 1/x, 1-x, ... (keep a canonical representative)
    reps = set()
    for x in xs:
        orb = {x, 1 / x, 1 - x, 1 / (1 - x), (x - 1) / x, x / (x - 1)}
        reps.add(min(orb, key=lambda t: (abs(t.numerator) + t.denominator, t)))
    return sorted(reps, key=lambda t: (abs(t.numerator) + t.denominator, t))
_inv2 = {}
def li2(x, p):
    if p not in _inv2:
        inv = [0, 1] + [0] * (p - 2)
        for k in range(2, p): inv[k] = (p - (p // k) * inv[p % k] % p) % p
        _inv2[p] = [v * v % p for v in inv]
    iv = _inv2[p]
    xv = x.numerator * pow(x.denominator, -1, p) % p
    s = 0; t = 1
    for k in range(1, p):
        t = t * xv % p; s += t * iv[k]
    return s % p
def fit(i, coef):
    fam, z, A, B, D = SERIES[i]
    S = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)))
    S = [l for l in S if l <= 50]
    X_s = sunits(S)[:40]
    rows = []; F = {'L': []}
    for x in X_s: F[f'Li2({x})'] = []
    for a in range(len(S)):
        for b in range(a, len(S)): F[f'q{S[a]}q{S[b]}'] = []
    for p, ch, Sp, L in load(i):
        if p < 200 or p > 1200: continue
        if any(Fr(c).denominator % p == 0 for c in coef.values()): continue
        X = sum((Fr(c).numerator * pow(Fr(c).denominator, -1, p * p)) * qlog(int(n[1:]), 0, 1, 2, p)[0] for n, c in coef.items()) % (p * p)
        w = (Sp - A * ch * p - ch * p * p * X) % p ** 4
        if w % p ** 3: return dict(i=i, status='mod p^3 fails')
        rows.append((p, ch * (w // p ** 3) % p)); F['L'].append(ch * L % p)
        for x in X_s: F[f'Li2({x})'].append(li2(x, p) if all(t % p for t in (x.numerator, x.denominator)) else 0)
        qs = {l: qlog(l, 0, 1, 2, p)[0] % p for l in S}
        for a in range(len(S)):
            for b in range(a, len(S)): F[f'q{S[a]}q{S[b]}'].append(qs[S[a]] * qs[S[b]] % p)
    names = list(F)
    sol = lll_fit(rows, [F[n] for n in names])
    if not sol: return dict(i=i, status='no sol')
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, W=coef, nfeat=len(names), height=max(map(abs, b)),
                fit={n: str(Fr(c, b[-1])) for n, c in zip(names, b[:-1]) if c})
if __name__ == '__main__':
    recs = json.load(open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p2.json')))
    want = set(map(int, sys.argv[1:]))
    out = []
    for rec in recs:
        if want and rec['i'] not in want: continue
        st = rec['status']
        if '/' not in st or st.split('/')[0] != st.split('/')[1]: continue
        if any(not k.startswith('q') for k in rec['coef']): continue
        r = fit(rec['i'], rec['coef']); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3dilog.json'), 'w'), indent=1)
