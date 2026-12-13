"""p^3 term with the p-adic-log lift of the fitted p^2 term.
For alpha in Q or a quadratic field, Lg(alpha) := log_p(alpha^(p^2-1)) / (p (p+1))  mod p^2  (canonical (a,b) components);
X^ := sum c_n Lg-component, and
   chi(p) (S_p - A chi(p) p - chi(p) p^2 X^) / p^3  ==  c L(3-p,chi) chi(p) + kappa X^2 + mu X + nu   (mod p)  ?"""
import sys, os, json, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
def qlog(u, v, w, m, p):
    """(a, b) mod p^2 with log_p(alpha^(p^2-1)) = p (p+1) (a + b sqrt m) + O(p^4), alpha = (u + v sqrt m)/w"""
    M = p ** 4
    def mulq(x, y): return ((x[0] * y[0] + m * x[1] * y[1]) % M, (x[0] * y[1] + x[1] * y[0]) % M)
    r = (1, 0); b = (u % M, v % M); e = p * p - 1
    while e:
        if e & 1: r = mulq(r, b)
        b = mulq(b, b); e >>= 1
    wi = pow(pow(w, p * p - 1, M), -1, M); r = (r[0] * wi % M, r[1] * wi % M)
    y = ((r[0] - 1) % M, r[1] % M)          # alpha^N = 1 + y, y divisible by p
    assert y[0] % p == 0 and y[1] % p == 0
    # log(1+y) = y - y^2/2 + y^3/3 mod p^4 (y^4 = O(p^4))
    y2 = mulq(y, y); y3 = mulq(y2, y)
    i2 = pow(2, -1, M); i3 = pow(3, -1, M) if p != 3 else None
    lg = ((y[0] - y2[0] * i2 + y3[0] * i3) % M, (y[1] - y2[1] * i2 + y3[1] * i3) % M)
    assert lg[0] % p == 0 and lg[1] % p == 0
    d = pow(p + 1, -1, p ** 3)
    return ((lg[0] // p) * d % (p * p), (lg[1] // p) * d % (p * p))
def feature_value(name, p):
    """returns the mod-p^2 value of a feature named as in fit_p2 / fit_cm / fit_genus"""
    if re.fullmatch(r'q\d+', name):
        l = int(name[1:]); return qlog(l, 0, 1, 2, p)[0]
    m_ = re.fullmatch(r'b(\d+)', name) or re.fullmatch(r'beta(\d+)', name)
    if m_:
        k = int(m_.group(1)); x, y = fund_unit(k); return qlog(x, y, 1, k, p)[1]
    m_ = re.fullmatch(r'b\d+\^\d+\[(-?\d+),(-?\d+),(\d+)\]', name)
    if m_:
        return ('CM', int(m_.group(1)), int(m_.group(2)), int(m_.group(3)))
    m_ = re.fullmatch(r'Im\[(-?\d+)\]\((-?\d+),(-?\d+),(\d+)\)N=.*', name)
    if m_:
        mm = int(m_.group(1)); u, v, w = int(m_.group(2)), int(m_.group(3)), int(m_.group(4))
        return qlog(u, v, w, mm, p)[1]
    raise ValueError(name)
import glob
LV = {}
for f_ in glob.glob(os.path.join(ROOT, 'data', 'lvals', 'odd_*.txt')):
    dd = int(os.path.basename(f_)[4:-4])
    if abs(dd) > 60: continue
    tab = {}
    for l_ in open(f_):
        a_ = l_.split()
        if a_[1] != 'ERR': tab[int(a_[0])] = int(a_[1])
    LV[dd] = tab
def fit3(rec, field_m):
    i = rec['i']; fam, z, A, B, D = SERIES[i]; coef = {k: Fr(v) for k, v in rec['coef'].items()}
    rows = []; F = {'L': [], 'X2': [], 'X': [], 'one': []}
    base = list(coef)
    for l_ in sorted(set(sp.primefactors(abs(z.numerator * z.denominator * A * B) * 6))):
        if f'q{l_}' not in base: base.append(f'q{l_}')
    for dd in LV: F[f'L{dd}'] = []
    for a_ in range(len(base)):
        for b_ in range(a_, len(base)): F[f'{base[a_]}*{base[b_]}'] = []
        F[f'chi.{base[a_]}'] = []; F[base[a_]] = []
    for p, ch, S, L in load(i):
        if p < 200 or any(c.denominator % p == 0 for c in coef.values()) or (field_m and field_m % p == 0): continue
        X = 0; fvals = {}
        for n in base:
            fv = feature_value(n, p)
            if isinstance(fv, tuple): fv = qlog(fv[1], fv[2], fv[3], field_m, p)[1]
            fvals[n] = fv % p
            if n in coef:
                c = coef[n]; X += (c.numerator * pow(c.denominator, -1, p * p)) * fv
        X %= p * p
        w = (S - A * ch * p - ch * p * p * X) % p ** 4
        if w % p ** 3: return dict(i=i, status=f'lift fails mod p^3 at {p}')
        r = ch * (w // p ** 3) % p; x = X % p
        if any(p not in LV[dd] for dd in LV): continue
        for dd in LV: F[f'L{dd}'].append(ch * LV[dd][p] % p)
        rows.append((p, r)); F['L'].append(ch * L % p); F['X2'].append(x * x % p); F['X'].append(x); F['one'].append(1)
        for a_ in range(len(base)):
            for b_ in range(a_, len(base)): F[f'{base[a_]}*{base[b_]}'].append(fvals[base[a_]] * fvals[base[b_]] % p)
            F[f'chi.{base[a_]}'].append(ch * fvals[base[a_]] % p); F[base[a_]].append(fvals[base[a_]])
        if len(rows) >= 220: break
    quad = [k for k in F if '*' in k]; lin = list(base); chil = [k for k in F if k.startswith('chi.')]
    Ls = [k for k in F if k.startswith('L-')]
    for names in (['L'], ['L', 'X2'], ['L'] + quad, ['L'] + quad + lin, ['L'] + quad + lin + ['one'], ['L'] + quad + lin + chil + ['one'], Ls + quad, Ls + quad + lin + ['one']):
        sol = lll_fit(rows, [F[n] for n in names])
        if sol:
            b = min(sol, key=lambda v: max(abs(x) for x in v))
            if max(map(abs, b)) < 10 ** 7:
                return dict(i=i, fam=fam, z=str(z), A=A, B=B, D=D, W=rec['coef'], p3={n: str(Fr(c, b[-1])) for n, c in zip(names, b[:-1])})
    return dict(i=i, fam=fam, z=str(z), status='no p^3 fit')
if __name__ == '__main__':
    src = sys.argv[1]
    recs = json.load(open(os.path.join(ROOT, 'data', 'anomalous', src)))
    out = []
    for rec in recs:
        st = rec.get('status', '')
        if '/' not in st or st.split('/')[0] != st.split('/')[1]: continue
        D = rec.get('D', SERIES[rec['i']][4]); m = D // 4 if D % 4 == 0 else D
        try: r = fit3(rec, m)
        except Exception as e: r = dict(i=rec['i'], status='error ' + repr(e))
        out.append(r); print(json.dumps(r), flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'anomalous', 'p3_' + src), 'w'), indent=1)
