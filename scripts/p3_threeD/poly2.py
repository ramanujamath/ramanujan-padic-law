"""The 2-adic local polynomials W_2(X) of bigcm.py for the five series (the W_2 displayed after Lemma lem:P3bigloc): list every polynomial that
occurs for the given n, with the invariants (ord_2 N(lambda), b modulo 1) of the lambda where it occurs.
Usage: python3 poly2.py z n1 n2 ...      (writes data/anomalous/p3_threeD/poly2_<z>.json)"""
import sys, os, json, runpy
from fractions import Fraction as Fr
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
z = sys.argv[1]; ns = [int(a) for a in sys.argv[2:]]
sys.argv = sys.argv[:1]
M = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib'); M['CHECK3'] = False
bk = M['Book'](z); dF = bk.dF
seen = defaultdict(set)
for n in ns:
    Kb = int(n / (2 * dF**0.5) * 2 * dF) + 1
    for kb in range(-Kb, Kb + 1):
        b = Fr(kb, 2 * dF)
        if dF * b * b >= Fr(n, 2)**2: continue
        W, d, st, c = bk.W_counted(2, (Fr(n, 2), b))
        if W == 0 and d == 0: continue
        while len(c) > 1 and c[-1] == 0: c = c[:-1]
        Nl = Fr(n, 2)**2 - dF * b * b
        seen[' '.join(str(x) for x in c)].add((M['ordp'](Nl, 2), str(b - (b.numerator // b.denominator))))
out = {k: sorted(v) for k, v in seen.items()}
for k, v in out.items(): print(k, '|', v[:12])
json.dump(out, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'poly2_' + z.replace('/', '_') + '.json'), 'w'), indent=1)
