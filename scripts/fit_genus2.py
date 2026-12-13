"""Targeted genus-field fit: given the fundamental discriminant dK of the CM point (and optional extra prime
discriminants for the conductor), use the genus field's quadratic subfields only."""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from quad_feature import blog
from fit_cm import find_pi
from fit_genus import sqfree, fdisc
def prime_discs(d):
    out = []
    for l, e in sp.factorint(abs(d)).items():
        if l == 2: continue
        out.append(l if l % 4 == 1 else -l)
    rest = d // math.prod(out) if out else d
    if rest != 1: out.append(rest)          # -4, 8 or -8
    assert math.prod(out) == d, (d, out)
    return out
def subfields(pdiscs):
    out = set()
    for r in range(1, len(pdiscs) + 1):
        for S in itertools.combinations(pdiscs, r):
            out.add(math.prod(S))
    return sorted(out)
def fit(i, pd, NFIT=170):
    fam, z, A, B, D = SERIES[i]
    rows = [(p, r) for p, r in p2_rows(i) if p > 200]
    Ls = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)))
    names, feats = [], []
    for l in Ls:
        names.append(f'q{l}'); feats.append([fq(l, p) for p, _ in rows])
    for d in subfields(pd):
        if d > 0:
            k = sqfree(d)
            if k == 1: continue
            names.append(f'beta{k}'); feats.append([beta(k, p) if k % p else 0 for p, _ in rows])
        else:
            m = d // 4 if d % 4 == 0 else d
            for l in Ls:
                if sp.kronecker_symbol(d, l) != 1: continue
                pi = find_pi(d, l)
                if not pi: continue
                (u, v, w), kk = pi
                X = [blog(u, v, w, m, p) for p, _ in rows]
                if any(x is None for x in X): continue
                names.append(f'Im[{m}]({u},{v},{w})N={l}^{kk}'); feats.append([x[1] for x in X])
    sol = lll_fit(rows[:NFIT], [f[:NFIT] for f in feats])
    if not sol: return dict(i=i, status='no sol', names=names)
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    coef = {n: Fr(c, b[-1]) for n, c in zip(names, b[:-1]) if c}
    ok = 0
    for j, (p, r) in enumerate(rows):
        if b[-1] % p == 0: continue
        val = sum((c.numerator * pow(c.denominator, -1, p)) * feats[names.index(n)][j] for n, c in coef.items()) % p
        ok += (val == r % p)
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, pd=pd, status=f'{ok}/{len(rows)}', nfeat=len(names),
                coef={k: str(v) for k, v in coef.items()}, height=max(map(abs, b)))
TARGETS = {14: [-8, -3, -7], 15: [-8, -3, 13], 19: [-4, -3, -11], 22: [-4, -3, -59], 31: [-8, -4, -3], 33: [-8, 29, -4],
           36: [-8, -11, -4], 42: [-4, -3, -19], 43: [-4, -3, 5, -31] , 49: [-8, -3, -17, -4], 55: [-7, -3, -4, 8],
           59: [-3, 17, -4, 8], 60: [-15 // -3 * -1, -3, -4, 8], 62: [-3, 41, -4, 8], 64: [-3, 89, -4, 8], 69: [5, -19, -4, 8]}
if __name__ == '__main__':
    out = []
    for i in (map(int, sys.argv[1:]) if len(sys.argv) > 1 else TARGETS):
        r = fit(i, TARGETS[i]); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_genus2.json'), 'w'), indent=1)
