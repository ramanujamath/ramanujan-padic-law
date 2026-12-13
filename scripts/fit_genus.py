"""Combined fit of the p^2 term: features from the genus field of the CM point.
   q_p(l)            l | 6 z A B D
   beta_k(p)         real quadratic units, k > 1 squarefree, k | prod(l | 6 z A B D)  (k <= 10^4)
   Im-log b_d(pi_l)  for imaginary quadratic d' = squarefree part of D*k (all k as above, plus D itself),
                     pi_l of norm l^j, l | 6 z A B split in Q(sqrt d')."""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from quad_feature import blog
from fit_cm import find_pi
def sqfree(n):
    s = 1 if n > 0 else -1
    for l, e in sp.factorint(abs(n)).items():
        if e % 2: s *= l
    return s
def fdisc(m): return m if m % 4 == 1 else 4 * m
def features(i, rows):
    fam, z, A, B, D = SERIES[i]
    Ls = sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B * D) * 6)))
    names, feats = [], []
    for l in Ls:
        names.append(f'q{l}'); feats.append([fq(l, p) for p, _ in rows])
    ks = set()
    for r in range(1, len(Ls) + 1):
        for S in itertools.combinations(Ls, r):
            k = math.prod(S)
            if k <= 10 ** 4: ks.add(k)
    for k in sorted(ks):
        if any(k % p == 0 for p, _ in rows): continue
        try: X = [beta(k, p) for p, _ in rows]
        except Exception: continue
        names.append(f'beta{k}'); feats.append(X)
    ds = {sqfree(D)} | {sqfree(D * k) for k in ks if sqfree(D * k) < 0}
    for m in sorted(ds):
        Dm = fdisc(m)
        if abs(Dm) > 10 ** 5: continue
        for l in Ls:
            if sp.kronecker_symbol(Dm, l) != 1: continue
            pi = find_pi(Dm, l)
            if not pi: continue
            (u, v, w), kk = pi
            mm = Dm // 4 if Dm % 4 == 0 else Dm
            X = [blog(u, v, w, mm, p) for p, _ in rows]
            if any(x is None for x in X): continue
            names.append(f'Im[{m}]({u},{v},{w})N={l}^{kk}'); feats.append([x[1] for x in X])
    return names, feats
def fit(i, NFIT=170):
    rows = [(p, r) for p, r in p2_rows(i) if p > 200]
    names, feats = features(i, rows)
    fitr = rows[:NFIT]
    sol = lll_fit(fitr, [f[:NFIT] for f in feats])
    if not sol: return dict(i=i, status='no sol', nfeat=len(names))
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    coef = {n: Fr(c, b[-1]) for n, c in zip(names, b[:-1]) if c}
    ok = 0
    for j, (p, r) in enumerate(rows):
        if b[-1] % p == 0: continue
        val = sum((c.numerator * pow(c.denominator, -1, p)) * feats[names.index(n)][j] for n, c in coef.items()) % p
        ok += (val == r % p)
    fam, z, A, B, D = SERIES[i]
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, status=f'{ok}/{len(rows)}', nfeat=len(names),
                coef={k: str(v) for k, v in coef.items()}, height=max(map(abs, b)))
if __name__ == '__main__':
    out = []
    for i in map(int, sys.argv[1:]):
        r = fit(i); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_genus.json'), 'w'), indent=1)
