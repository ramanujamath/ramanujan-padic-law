"""lem:P3bigloc(d): the 2-adic local polynomial W_2(X) of bigcm.py for EVERY class of lambda = n/2 + (y/(2 d_F)) sqrt(d_F),
(n mod 2^A odd, y mod 2^A), from the exact counts with L_2 modulo 2^6; checks W_2 = c (mu odd), c (1 - X^2) (2 || mu),
mu = y^2 - d_F n^2, with one constant c per series, c_k = 0 for 3 <= k <= K, and Diff at 2 <=> 2 || mu.
Usage: python3 poly2_classes.py z [A]   -> json line appended to data/anomalous/p3_threeD/poly2_classes.jsonl"""
import sys, os, json, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
z = sys.argv[1]; A = int(sys.argv[2]) if len(sys.argv) > 2 else 6
sys.argv = sys.argv[:1]
Mo = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib')
bk = Mo['Book'](z); dF = bk.dF; ordp = Mo['ordp']; hil = Mo['hil']
consts = set(); bad = []; K = None; ncl = 0
for n in range(1, 2**A, 2):
    for y in range(2**A):
        lam = (Fr(n, 2), Fr(y, 2 * dF))
        W, dd, st, c = bk.W_counted(2, lam)
        K = len(c) - 1
        mu = y * y - dF * n * n
        o = ordp(mu, 2)
        Nl = Fr(n, 2)**2 - dF * Fr(y, 2 * dF)**2
        diff = hil(Nl / bk.Nalpha, -3, 2) == -1
        if o == 0: ok = all(x == 0 for x in c[1:]) and not diff; cst = c[0]
        elif o == 1: ok = c[1] == 0 and c[2] == -c[0] and all(x == 0 for x in c[3:]) and diff; cst = c[0]
        else: ok = False; cst = None
        consts.add(str(cst)); ncl += 1
        if not ok: bad.append((n, y, [str(x) for x in c], o, diff))
res = dict(z=z, dF=dF, A=A, classes=ncl, K=K, constants=sorted(consts), mismatches=bad[:10], n_mismatch=len(bad),
           ord2_4dF_Nalpha=ordp(4 * dF * bk.Nalpha, 2))
print(json.dumps(res))
with open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'poly2_classes.jsonl'), 'a') as f: f.write(json.dumps(res) + '\n')
