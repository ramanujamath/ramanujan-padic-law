"""One l-adic local term with explicit l-adic precision and number of series terms, accepted only if the rational
reconstruction is the same at two precisions.  Usage: python3 run_one.py z p lprec N l"""
import os, sys, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import local_gz_h4 as LG
DD = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
z, p, lprec, N, l = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
tag = z.replace('/', '_').replace('-', 'm') + f'_{p}'
ex = json.load(open(os.path.join(DD, f'padic_exact_{tag}.json'))); LG.setup(100)
vals = []
for pr in (lprec, (3 * lprec) // 2):
    det, _, tot = LG.local_terms(ex, l, prec=pr, N=N)
    vals.append(Fr(str(tot)) * p); print(pr, vals[-1], flush=True)
if vals[0] == vals[1]:
    row = {'z': z, 'p': p, 'l': l, 'p_e_l': str(vals[0]), 'lprec': lprec, 'N': N, 'stable': True}
    with open(os.path.join(DD, 'padic_local_terms.jsonl'), 'a') as f: f.write(json.dumps(row) + '\n')
    print(json.dumps(row))
