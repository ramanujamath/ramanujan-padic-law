"""p^3 term for series whose p^2 term involves a quadratic field F = Q(sqrt m) (real units beta_k, or Im-logs in the CM
field).  Features:  L(3-p,chi);  products of the base logs (mod p);  finite dilogarithms Li2_p(x) of rational S-units;
and both components (a, b) of Li2_p(alpha) = sum alpha^k/k^2 in F_p[sqrt m] for small S-units alpha of F with 1-alpha an
S-unit (S = primes | 6zAB)."""
import sys, os, json, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from fit_p3log import qlog, feature_value
from fit_p3dilog import sunits, li2, _inv2
def smooth(n, S):
    n = abs(n)
    if n == 0: return False
    for l in S:
        if l <= 1: continue
        while n % l == 0: n //= l
    return n == 1
def quad_sunits(m, S, U=30, W=(1, 2), cap=10):
    out = []
    for w in W:
        if w == 2 and m % 4 != 1: continue
        for v in range(1, U):
            for u in range(-U, U + 1):
                if w == 2 and (u - v) % 2: continue
                if math.gcd(math.gcd(u, v), w) != 1: continue
                Nn = u * u - m * v * v
                if Nn == 0 or not smooth(Nn, S + [w]): continue
                u1 = w - u; N1 = u1 * u1 - m * v * v          # 1 - alpha = (w - u - v sqrt m)/w
                if N1 == 0 or not smooth(N1, S + [w]): continue
                out.append((u, v, w))
    out.sort(key=lambda t: abs(t[0]) + abs(t[1]))
    return out[:cap]
def li2q(u, v, w, m, p):
    """Li2_p(alpha) in F_p[sqrt m], alpha = (u + v sqrt m)/w: returns (a, b)"""
    if p not in _inv2:
        inv = [0, 1] + [0] * (p - 2)
        for k in range(2, p): inv[k] = (p - (p // k) * inv[p % k] % p) % p
        _inv2[p] = [x * x % p for x in inv]
    iv = _inv2[p]; wi = pow(w, -1, p); x0, x1 = u * wi % p, v * wi % p
    a = b = 0; t0, t1 = 1, 0
    for k in range(1, p):
        t0, t1 = (t0 * x0 + m * t1 * x1) % p, (t0 * x1 + t1 * x0) % p
        a += t0 * iv[k]; b += t1 * iv[k]
    return a % p, b % p
import subprocess
LI2Q = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'c', 'li2q')
def li2_table(m, elems, pmin=200, pmax=2000):
    """{p: [(a,b) or None per element]} via the C program"""
    if not elems: return {}
    args = [LI2Q, str(pmin), str(pmax), str(m)] + [str(x) for e in elems for x in e]
    out = subprocess.run(args, capture_output=True, text=True, check=True).stdout
    tab = {}
    for line in out.splitlines():
        a = line.split(); p = int(a[0]); vals = []
        for j in range(len(elems)):
            x, y = a[1 + 2 * j], a[2 + 2 * j]
            vals.append(None if x == 'x' else (int(x), int(y)))
        tab[p] = vals
    return tab
import glob as _g
LVO = {}
for f_ in _g.glob(os.path.join(ROOT, 'data', os.environ.get('LVDIR', 'lvals'), 'odd_*.txt')):
    dd = int(os.path.basename(f_)[4:-4])
    if abs(dd) > int(os.environ.get('LVMAX', 60)): continue
    tab = {}
    for l_ in open(f_):
        a_ = l_.split()
        if a_[1] != 'ERR': tab[int(a_[0])] = int(a_[1])
    LVO[dd] = tab
def fit(rec, field_m):
    i = rec['i']; fam, z, A, B, D = SERIES[i]; coef = {k: Fr(v) for k, v in rec['coef'].items()}
    S = sorted(l for l in set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6)) if l <= 50)
    base = list(coef) + [f'q{l}' for l in S if f'q{l}' not in coef]
    # quadratic fields involved
    fields = set()
    for n in coef:
        mm = re.fullmatch(r'b(\d+)', n) or re.fullmatch(r'beta(\d+)', n)
        if mm: fields.add(int(mm.group(1)))
        if '[' in n: fields.add(field_m)
    rat = sunits(S, 100)[:12]
    quads = {m_: quad_sunits(m_, S) for m_ in fields}
    rat_el = [(x.numerator, 0, x.denominator) for x in rat]
    rt = li2_table(0, rat_el)
    qt = {m_: li2_table(m_, lst) for m_, lst in quads.items()}
    rows = []; F = {'L': []}
    for dd in LVO: F[f'L{dd}'] = []
    for a_ in range(len(base)):
        for b_ in range(a_, len(base)): F[f'{base[a_]}*{base[b_]}'] = []
    for x in rat: F[f'Li2({x})'] = []
    for m_, lst in quads.items():
        for (u, v, w) in lst: F[f'Li2a[{m_}]({u},{v},{w})'] = []; F[f'Li2b[{m_}]({u},{v},{w})'] = []
    for p, ch, Sp, L in load(i):
        if p < 200 or p > 2000: continue
        if any(c.denominator % p == 0 for c in coef.values()) or any(m_ % p == 0 for m_ in fields): continue
        X = 0; fv = {}
        for n in base:
            f = feature_value(n, p)
            if isinstance(f, tuple): f = qlog(f[1], f[2], f[3], field_m, p)[1]
            fv[n] = f % p
            if n in coef: X += (coef[n].numerator * pow(coef[n].denominator, -1, p * p)) * f
        X %= p * p
        w_ = (Sp - A * ch * p - ch * p * p * X) % p ** 4
        if w_ % p ** 3: return dict(i=i, status=f'lift fails at {p}')
        if any(p not in LVO[dd] for dd in LVO): continue
        rows.append((p, ch * (w_ // p ** 3) % p)); F['L'].append(ch * L % p)
        for dd in LVO: F[f'L{dd}'].append(ch * LVO[dd][p] % p)
        for a_ in range(len(base)):
            for b_ in range(a_, len(base)): F[f'{base[a_]}*{base[b_]}'].append(fv[base[a_]] * fv[base[b_]] % p)
        for j, x in enumerate(rat):
            v_ = rt[p][j]; F[f'Li2({x})'].append(v_[0] if v_ else 0)
        for m_, lst in quads.items():
            for j, (u, v, w) in enumerate(lst):
                v_ = qt[m_][p][j]; aa, bb = v_ if v_ else (0, 0)
                F[f'Li2a[{m_}]({u},{v},{w})'].append(aa); F[f'Li2b[{m_}]({u},{v},{w})'].append(bb)
    names = list(F)
    sol = lll_fit(rows, [F[n] for n in names])
    if not sol: return dict(i=i, status='no sol')
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, W=rec['coef'], nfeat=len(names), nrows=len(rows),
                height=max(map(abs, b)), fit={n: str(Fr(c, b[-1])) for n, c in zip(names, b[:-1]) if c})
if __name__ == '__main__':
    out = []
    for src in ('fit_p2.json', 'fit_cm.json'):
        for rec in json.load(open(os.path.join(ROOT, 'data', 'anomalous', src))):
            st = rec.get('status', '')
            if '/' not in st or st.split('/')[0] != st.split('/')[1]: continue
            if all(k.startswith('q') for k in rec['coef']): continue
            if any(o['i'] == rec['i'] for o in out): continue
            D = SERIES[rec['i']][4]; m = D // 4 if D % 4 == 0 else D
            r = fit(rec, m); out.append(r)
            print(json.dumps({k: r.get(k) for k in ('i', 'fam', 'z', 'W', 'nfeat', 'nrows', 'height', 'status')}), flush=True)
            json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'fit_p3quad.json'), 'w'), indent=1)
