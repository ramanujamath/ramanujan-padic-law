"""Test whether the p^2 residue r_p (fit_p2.p2_rows) of the failing series is c * L(k,psi) or c * chi(p) L(k,psi)
for a single character psi (odd: L(3-p,psi); even: L(2-p,psi)) from data/lvals."""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_p2 import *
from single_feature import ratio_const
LV = {}
for f in glob.glob(os.path.join(ROOT, 'data', 'lvals', '*.txt')):
    name = os.path.basename(f)[:-4]; d = {}
    for l in open(f):
        a = l.split()
        if a[1] != 'ERR': d[int(a[0])] = int(a[1])
    LV[name] = d
def test(i):
    fam, z, A, B, D = SERIES[i]
    rows = [(p, r) for p, r in p2_rows(i) if 50 < p <= 2000]
    hits = []
    for name, d in LV.items():
        for tw in (1, D):
            rr = [(p, r) for p, r in rows if p in d]
            X = [d[p] * sp.kronecker_symbol(tw, p) for p, _ in rr]
            c = ratio_const(rr, X)
            if c: hits.append((name, 'chi*' if tw != 1 else '', str(c)))
    return hits
if __name__ == '__main__':
    for i in map(int, sys.argv[1:]):
        print(i, SERIES[i][0], SERIES[i][1], SERIES[i][4], test(i), flush=True)
