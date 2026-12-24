r"""The terms with Diff above 2 for the five (10,3,9) series of class number 4 (sec/cycles.tex, after rem:P3Cuniform).

Uses the closed local factors of Lemma lem:P3bigloc and the displayed W_2 (scripts/p3_threeD/closed_big.py, class
Closed) and checks that the coefficient of log 2 in S_z(n) is a constant multiple of a_n(6.4.a.a), namely
2 ord_2(W_z) a_n / gamma_z, for every n <= N prime to 6 den(z) (Observation obs:P3bigE stated this for its lists of n).
Usage: python3 diff2_big.py N   ->  data/anomalous/p3_cusp/diff2_big.json
"""
import sys, os, json, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv, N = sys.argv[:1], int(sys.argv[1])
CB = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD', 'closed_big.py'), run_name='lib')
D2 = runpy.run_path(os.path.join(HERE, 'diff2_alln.py'), run_name='lib')
a = D2['a6'](N)
GAM = {'-1/108': Fr(7), '1/324': Fr(-5), '-1/2700': Fr(19), '-1/24300': Fr(31), '1/39204': Fr(-17, 2)}
ORD2W = {'-1/108': -2, '1/324': -2, '-1/2700': -2, '-1/24300': 10, '1/39204': 2}
DEN = {'-1/108': 108, '1/324': 324, '-1/2700': 2700, '-1/24300': 24300, '1/39204': 39204}
res = {}
for z in GAM:
    C = CB['Closed'](z); bad = []; cnt = 0
    for n in range(1, N + 1):
        if any(n % p == 0 for p in (2, 3)) or any(n % p == 0 for p in (5, 11) if DEN[z] % p == 0): continue
        s2 = C.S(n).get(2, Fr(0)); cnt += 1
        if GAM[z] * s2 != 2 * ORD2W[z] * a[n]: bad.append((n, str(s2), a[n]))
    res[z] = {'n_tested': cnt, 'N': N, 'mismatches': bad}
    print(z, res[z], flush=True)
os.makedirs(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_cusp'), exist_ok=True)
json.dump(res, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_cusp', 'diff2_big.json'), 'w'), indent=1)
