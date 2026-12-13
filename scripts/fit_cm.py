"""Fit the p^2 term with features from the CM field K = Q(sqrt D):
   q_p(l) for primes l | 6 z A B,  and Im-logs b(pi_l) (quad_feature.blog) of elements pi_l of K whose norm is a power of a
   split prime l | 6 z A B.   r_p == sum a_l q_p(l) + sum c_l b(pi_l)   (mod p)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from quad_feature import blog
def field(D):
    m = D // 4 if D % 4 == 0 else D
    return m, (D % 4 == 1)          # elements (u + v sqrt m)/w with w = 2 allowed when D == 1 mod 4
def find_pi(D, l, H=60):
    m, half = field(D)
    best = None
    for kpow in range(1, 7):
        N = l ** kpow
        for v in range(1, 400):
            for w in ((1, 2) if half else (1,)):
                # (u^2 - m v^2)/w^2 = N
                u2 = N * w * w + m * v * v
                if u2 < 0: continue
                u = math.isqrt(u2)
                if u * u != u2: continue
                if w == 2 and (u - v) % 2: continue
                if math.gcd(math.gcd(u, v), w) != 1 and w == 1 and math.gcd(u, v) != 1: continue
                # exclude elements that are l^j * (something of smaller norm) -- keep primitive
                if math.gcd(u, v) % l == 0: continue
                return (u, v, w), kpow
    return None
def fit_cm(i, extra_l=()):
    fam, z, A, B, D = SERIES[i]
    m, half = field(D)
    L = set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)) | set(extra_l)
    rows = [(p, r) for p, r in p2_rows(i) if p > 89 and m % p]
    names, feats = [], []
    for l in sorted(L):
        names.append(f'q{l}'); feats.append([fq(l, p) for p, _ in rows])
        if sp.kronecker_symbol(D, l) == 1:
            pi = find_pi(D, l)
            if pi:
                (u, v, w), k = pi
                X = [blog(u, v, w, m, p) for p, _ in rows]
                if all(x is not None for x in X):
                    names.append(f'b{l}^{k}[{u},{v},{w}]'); feats.append([x[1] for x in X])
    fit = rows[:150]
    sol = lll_fit(fit, [f[:150] for f in feats])
    if not sol: return dict(i=i, status='no sol')
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    coef = {n: Fr(c, b[-1]) for n, c in zip(names, b[:-1]) if c}
    # validate
    ok = 0
    for j, (p, r) in enumerate(rows):
        if b[-1] % p == 0: continue
        val = sum((c.numerator * pow(c.denominator, -1, p)) * feats[names.index(n)][j] for n, c in coef.items()) % p
        ok += (val == r % p)
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, status=f'{ok}/{len(rows)}', coef={k: str(v) for k, v in coef.items()}, height=max(map(abs, b)))
if __name__ == '__main__':
    out = []
    for i in map(int, sys.argv[1:]):
        r = fit_cm(i); out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_cm.json'), 'w'), indent=1)
