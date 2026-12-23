"""Finite checks for Lemma lem:P3bigloc(a): for the five series, (i) the matrix of J on the basis of L has no 3 in its
denominators (t = 0 in splitlocal.SplitLocal), and (ii) the two binary Z_3-lattices L_3 cap W_+- (from a Smith basis of
pi_+) have discriminant 3 w with w = -1 mod 3, i.e. in -3 (Z_3^x)^2.  Writes data/anomalous/p3_threeD/local3_check.json."""
import os, sys, json, runpy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = sys.argv[:1]
B = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib')
SLm = runpy.run_path(os.path.join(HERE, 'splitlocal.py'), run_name='lib')
def v3(n):
    k = 0
    while n % 3 == 0 and n: n //= 3; k += 1
    return k
out = {}
for z in ['-1/108', '1/324', '-1/2700', '-1/24300', '1/39204']:
    bk = B['Book'](z)
    SL = SLm['SplitLocal'](3, bk.Jm, bk.dF, bk.Bm, 4)
    row = {'t': SL.t, 'J_denominators': sorted(set(x.denominator for r in bk.Jm for x in r))}
    for name, (a, b, c) in (('W+', SL.qp), ('W-', SL.Q34)):
        d = (b * b - 4 * a * c) % SL.M        # = 4 disc(Q) for Q = (a x^2 + b xy + c y^2)/2
        row[name] = {'v3_disc': v3(d), 'unit_mod3': (d // 3**v3(d)) % 3}
    row['ok'] = SL.t == 0 and all(row[k]['v3_disc'] == 1 and row[k]['unit_mod3'] == 2 for k in ('W+', 'W-'))
    out[z] = row; print(z, row)
json.dump(out, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'local3_check.json'), 'w'), indent=1)
