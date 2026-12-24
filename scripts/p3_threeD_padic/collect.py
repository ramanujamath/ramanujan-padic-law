"""Collect the l-adic local terms (padic_local_terms.jsonl, plus JSON rows printed in driver logs given as arguments),
compare with the exponents of cor:P3threeD (via gz_formula.py / eis_exponents.py and, at l = 2, 3, the full prediction
gamma_z S_z(p)[l] - 2 p ord_l W_z with the log 2 part ord_2(W_z) a_p), and write
data/anomalous/p3_threeD/padic_summary.json and the LaTeX table rows (printed)."""
import os, sys, json, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); DD = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
G = runpy.run_path(os.path.join(HERE, 'gz_formula.py'), run_name='lib')
CB = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD', 'closed_big.py'), run_name='lib')
an = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD', 'closed54.py'), run_name='lib')['an_644'](110)
K = {'-1/108': -2, '1/324': 1, '-1/2700': -2, '-1/24300': -2, '1/39204': Fr(1, 2)}
W = {'-1/108': {2: -2, 3: 2}, '1/324': {2: -2, 3: 1}, '-1/2700': {2: -2, 3: -4, 5: 4},
     '-1/24300': {2: 10, 3: 6, 5: -8}, '1/39204': {2: 2, 3: Fr(-5, 2), 11: Fr(1, 2)}}
def pred(z, p, l):
    Wz = W[z]; g = G['E']['SER'][z][2]
    if l == 2: return Wz[2] * (an[p] - 2 * p)
    if l == 3: return g * CB['Closed'](z).S(p).get(3, 0) - 2 * p * Wz[3]
    return K[z] * G['Phi'](z, p).get(l, 0) - p * Wz.get(l, 0)
rows = {}
srcs = [os.path.join(DD, 'padic_local_terms.jsonl')] + sys.argv[1:]
for fn in srcs:
    for line in open(fn):
        if not line.startswith('{'): continue
        try: r = json.loads(line)
        except Exception: continue
        if 'p_e_l' not in r: continue
        rows[(r['z'], r['p'], r['l'])] = Fr(r['p_e_l']) if len(r['p_e_l']) < 40 else None
out = []; bad = []
for (z, p, l), v in sorted(rows.items(), key=lambda t: (list(K).index(t[0][0]), t[0][1], t[0][2])):
    pr = pred(z, p, l)
    ok = None if v is None else (v == pr)      # None: the l-adic evaluation lost its precision (no value)
    out.append({'z': z, 'p': p, 'l': l, 'p_e_l': None if v is None else str(v), 'predicted': str(pr), 'match': ok})
    if ok is False: bad.append(out[-1])
json.dump({'rows': out, 'mismatches': bad, 'failed': [r for r in out if r['match'] is None]}, open(os.path.join(DD, 'padic_summary.json'), 'w'), indent=1)
by = {}
for r in out:
    if r['p_e_l'] is None: continue
    by.setdefault((r['z'], r['p']), []).append(r)
for (z, p), rs in by.items():
    nz = [r for r in rs if r['p_e_l'] != '0']
    print(z, p, 'n_l', len(rs), 'nonzero', len(nz), 'all match', all(r['match'] for r in rs),
          ' '.join(f"{r['l']}:{r['p_e_l']}" for r in rs))
print('mismatches', bad)

# LaTeX rows for the table of obs:P3hfpadic
TEX = {'-1/108': '-\\frac1{108}', '1/324': '\\frac1{324}', '-1/2700': '-\\frac1{2700}', '-1/24300': '-\\frac1{24300}',
       '1/39204': '\\frac1{39204}'}
lines = []
ntot = 0
for (z, p), rs in by.items():
    rs = sorted(rs, key=lambda r: r['l']); ntot += len(rs)
    ls = ','.join(str(r['l']) for r in rs); vs = ',\\ '.join(r['p_e_l'] for r in rs)
    lines.append(f"$({TEX[z]},{p})$ & ${ls}$: ${vs}$\\\\")
open(os.path.join(DD, 'padic_table.tex'), 'w').write('\n'.join(lines) + '\n')
print('table rows', len(lines), 'values', ntot)
