"""Round 3 of the four-large-series thread: the companion block d2 of cor:conjBd2 at the four large series.
d2 == (v_{p-1}/p) z^p 4c p^2 (T1 + p Y) mod p^4 (obs:companion), T1 = sum_{k<p}(A+Bk)s_k z^k mod p^2, Y mod p.
Step 1 (this script): compute T1 mod p^2 and Y mod p at the four series and fit T1 mod p^2 by lattice reduction against
the mod-p^2 lifts of the first-order logarithms of the p^2 term (imlog_lift of its generators, lambda_l), untwisted and
twisted by (m/p), plus p*chi_D(p)L(3-p,chi_D) (also twisted). Then fit Y mod p.
Usage: python3 scripts/large4_companion.py i PMAX     (i = 8, 10, 22, 64)"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from sympy.ntheory.modular import crt
import flint
from anomalous_catalogue import SERIES
from conjB_companion_sums import parts
from fit_p2 import load
from fit_p3q2 import imlog_lift, pari, kron, lam
FAM = {'6A (7,2,-8)': (7, 2, -8), '(10,3,9)': (10, 3, 9), 'Leg (54,21,729)': (54, 21, 729)}
def lll_mod(rows, feats, K=None):
    """rows: list of (modulus M_j, target t_j); feats: list of columns of values mod M_j. Small integer relation."""
    Ms = [M for M, _ in rows]; MM = math.prod(Ms); K = K or MM
    cols = [int(crt(Ms, [f[j] % Ms[j] for j in range(len(Ms))])[0]) for f in feats]
    Y = int(crt(Ms, [t % M for M, t in rows])[0]); w = cols + [(-Y) % MM]; n = len(w)
    B = [[1 if i == j else 0 for j in range(n)] + [K * w[i]] for i in range(n)]; B.append([0] * n + [K * MM])
    L = flint.fmpz_mat(B).lll()
    out = []
    for i in range(L.nrows()):
        row = [int(L[i, j]) for j in range(n + 1)]
        if row[-1] == 0 and row[n - 1] != 0: out.append(row[:n])
    return out
def series_data(i, pmax, pmin=11):
    fam, z, A, B, D = SERIES[i]; a, b, c = FAM[fam]
    terms = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'data', 'anomalous', 'fit_quadsub_all.json')))
    rec = ([x for x in terms if x['i'] == i] or [{}])[0].get('terms', {})
    gens = []; cf = []; m = None
    for k, v in rec.items():
        m = int(k.split('[')[1].split(']')[0]); gens.append(pari(k.split('=')[1])); cf.append(Fr(v))
    S = sp.primefactors(6 * z.denominator)
    Ltab = {p: L for p, ch, Sp, L in load(i)}
    out = []
    for p in sp.primerange(pmin, pmax):
        if p not in Ltab: continue
        if (z.numerator * z.denominator * A * B * c * D * (m or 1)) % p == 0: continue
        try:
            T1, Yv, vp1 = parts(a, b, c, z, A, B, p)
            il = [imlog_lift(g, m, p)[0] for g in gens]
        except (AssertionError, ZeroDivisionError, ValueError):
            continue
        M2 = p * p
        Xc = sum(c_.numerator * pow(c_.denominator, -1, M2) * v_ for c_, v_ in zip(cf, il)) % M2
        out.append(dict(p=p, Xc=Xc, T1=T1, Y=Yv, vp1=vp1, chi=int(sp.kronecker_symbol(D, p)), tw=kron(m, p) if m else 1, L=Ltab[p],
                        il=il, lam={l: lam(l, p) for l in S}))
    return dict(i=i, m=m, S=S, ngen=len(gens), rows=out, z=z, A=A, B=B, D=D, c=c)
def fit_T1(dat, nfit=120):
    rows = dat['rows']; names = []
    def feats(r):
        p = r['p']; M = p * p; f = {}
        f['X'] = r['Xc']; f['tw*X'] = r['tw'] * r['Xc']
        for l, v in r['lam'].items(): f[f'lam{l}'] = v; f[f'tw*lam{l}'] = r['tw'] * v
        f['p*chiL'] = p * r['chi'] * r['L']; f['p*tw*chiL'] = p * r['tw'] * r['chi'] * r['L']
        e = 1 if (-r['vp1'] // p) % p == 1 else -1
        for k in list(f): f['e*' + k] = e * f[k]
        return f
    F = [feats(r) for r in rows]; names = list(F[0])
    fitr = rows[:nfit]
    sol = lll_mod([(r['p'] ** 2, r['T1']) for r in fitr], [[F[j][n] for j in range(nfit)] for n in names])
    if not sol: return None
    b = min(sol, key=lambda v: max(abs(x) for x in v))
    co = {n: Fr(x, b[-1]) for n, x in zip(names, b[:-1]) if x}
    ok = 0
    for j in range(nfit, len(rows)):
        p = rows[j]['p']; M = p * p
        if any(c.denominator % p == 0 for c in co.values()): continue
        val = sum(c.numerator * pow(c.denominator, -1, M) * F[j][n] for n, c in co.items()) % M
        ok += val == rows[j]['T1'] % M
    return co, f'{ok}/{len(rows) - nfit}', max(map(abs, b))
if __name__ == '__main__':
    i = int(sys.argv[1]); pmax = int(sys.argv[2])
    dat = series_data(i, pmax)
    print('series', i, 'm', dat['m'], 'S', dat['S'], 'primes', len(dat['rows']), flush=True)
    r = fit_T1(dat)
    print('T1 fit:', r and ({k: str(v) for k, v in r[0].items()}, r[1], r[2]), flush=True)
    json.dump([{k: v for k, v in x.items()} for x in dat['rows']], open(f'/tmp/large4_comp_{i}.json', 'w'))
