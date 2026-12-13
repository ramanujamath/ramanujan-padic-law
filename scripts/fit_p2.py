"""Fit the p^2 term of the anomalous series (data/anomalous/NN.txt from run_anomalous.py).

For each series with S_p == A chi(p) p (mod p^2), set r_p = chi(p) (S_p - A chi(p) p)/p^2 mod p and look for
    r_p == sum_l a_l q_p(l) + sum_k b_k beta_k(p)   (mod p),   a_l, b_k rational and small,
with q_p(l) Fermat quotients and beta_k(p) the p-adic log coefficient of the fundamental unit eps_k of Q(sqrt k):
eps_k^{p^2-1} == 1 + p (alpha + beta sqrt k) (mod p^2)   (beta is independent of the choice of sqrt k).
Fit by LLL (python-flint) on the first NFIT primes, validated on all primes."""
import sys, os, math, json
from fractions import Fraction as Fr
import sympy as sp
from sympy.ntheory.modular import crt
import flint
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anomalous_catalogue import SERIES
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def load(i):
    rows = []
    for l in open(os.path.join(ROOT, 'data', os.environ.get('LAWDIR', 'anomalous'), f'{i:02d}.txt')):
        p, ch, S, L = l.split()
        if ch == 'ERR': continue
        rows.append((int(p), int(ch), int(S), int(L)))
    return rows

def fq(l, p): return ((pow(l, p - 1, p * p) - 1) // p) % p

_units = {}
def fund_unit(k):
    """fundamental unit (x, y) of Z[sqrt k] (x + y sqrt k), via continued fraction (Pell x^2 - k y^2 = +-1)"""
    if k in _units: return _units[k]
    a0 = math.isqrt(k); m, d, a = 0, 1, a0
    h1, h0, k1, k0 = a0, 1, 1, 0
    while True:
        if h1 * h1 - k * k1 * k1 in (1, -1): break
        m = d * a - m; d = (k - m * m) // d; a = (a0 + m) // d
        h1, h0 = a * h1 + h0, h1; k1, k0 = a * k1 + k0, k1
    _units[k] = (h1, k1); return _units[k]

def beta(k, p):
    x, y = fund_unit(k); M = p * p
    # (x + y s)^(p^2-1) in Z[s]/(s^2 - k) mod p^2
    def mulq(a, b): return ((a[0] * b[0] + k * a[1] * b[1]) % M, (a[0] * b[1] + a[1] * b[0]) % M)
    r = (1, 0); b = (x % M, y % M); e = p * p - 1
    while e:
        if e & 1: r = mulq(r, b)
        b = mulq(b, b); e >>= 1
    assert (r[0] - 1) % p == 0 and r[1] % p == 0
    return (r[1] // p) % p

def ratrec(a, m):
    r0, r1 = m, a % m; s0, s1 = 0, 1; B = math.isqrt(m // 2)
    while r1 > B:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > B or math.gcd(r1, abs(s1)) != 1: return None
    return Fr(r1, s1)

def lll_fit(rows, feats, K=None):
    ps = [p for p, _ in rows]; M = math.prod(ps); K = K or M
    cols = [int(crt(ps, [f[i] % p for i, p in enumerate(ps)])[0]) for f in feats]
    Y = int(crt(ps, [r % q for q, r in rows])[0]); w = cols + [(-Y) % M]; n = len(w)
    B = [[1 if i == j else 0 for j in range(n)] + [K * w[i]] for i in range(n)]; B.append([0] * n + [K * M])
    L = flint.fmpz_mat(B).lll()
    out = []
    for i in range(L.nrows()):
        row = [int(L[i, j]) for j in range(n + 1)]
        if row[-1] == 0 and row[n - 1] != 0: out.append(row[:n])
    return out

PRIMES_L = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
KS = [k for k in range(2, 43) if sp.factorint(k) and all(e == 1 for e in sp.factorint(k).values())]

def p2_rows(i):
    fam, z, A, B, D = SERIES[i]
    out = []
    for p, ch, S, L in load(i):
        w = (S - A * ch * p) % p ** 4
        if w % (p * p): return None
        out.append((p, ch * (w // (p * p)) % p))
    return out

def fit_series(i, NFIT=150):
    rows = p2_rows(i)
    if rows is None: return dict(i=i, status='not mod p^2')
    rows = [(p, r) for p, r in rows if p > 89]
    names = [f'q{l}' for l in PRIMES_L] + [f'b{k}' for k in KS]
    fit = rows[:NFIT]
    feats = [[fq(l, p) for p, _ in fit] for l in PRIMES_L] + [[beta(k, p) for p, _ in fit] for k in KS]
    sol = lll_fit(fit, feats)
    if not sol: return dict(i=i, status='no fit')
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    den = b[-1]
    coef = {n: Fr(c, den) for n, c in zip(names, b[:-1]) if c}
    # validate on all rows
    ok = 0
    for p, r in rows:
        if den % p == 0: continue
        val = sum((c.numerator * pow(c.denominator, -1, p)) * (fq(int(n[1:]), p) if n[0] == 'q' else beta(int(n[1:]), p)) for n, c in coef.items()) % p
        ok += (val == r % p)
    return dict(i=i, status=f'{ok}/{len(rows)}', coef={k: str(v) for k, v in coef.items()}, height=max(abs(x) for x in b))

if __name__ == '__main__':
    res = []
    idx = [int(a) for a in sys.argv[1:]] or range(len(SERIES))
    for i in idx:
        r = fit_series(i); fam, z, A, B, D = SERIES[i]
        r.update(fam=fam, z=str(z), A=A, B=B, D=D); res.append(r)
        print(json.dumps(r), flush=True)
    json.dump(res, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p2.json'), 'w'), indent=1)
