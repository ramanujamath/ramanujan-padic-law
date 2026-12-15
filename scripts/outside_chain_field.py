"""Twist fields of the nine Franel^4 / Cooper 7 / AZ series.

m_z = D_fam * d(tau_z) * P(z) modulo squares, with d(tau_z) the CM discriminant of the point on X
(data/anomalous/outside/chain/models.log, part (5)) and D_fam = disc(chi_fam) = 1, 1, -3.
Compares Q(sqrt m_z) with the field of the fitted W_z, checks that the primes in the support of W_z split
in that field, and checks X_p == b_p(W) mod p for 1/5776 with W = 7787 - 261 sqrt(-95)
(data/anomalous/p2_quadsub_summary.json).  Writes data/anomalous/outside/chain/field.json.
"""
import json, os, sys
from fractions import Fraction as F
from sympy import factorint, legendre_symbol
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from quad_feature import blog


def sqf(r):
    r = F(r); n = r.numerator * r.denominator; s = -1 if n < 0 else 1; out = 1
    for p, e in factorint(abs(n)).items():
        if e % 2: out *= p
    return s * out


def splits(m, l):
    if m == 1: return True
    d = m if m % 4 == 1 else 4 * m
    if d % l == 0: return False
    if l == 2: return d % 8 == 1
    return legendre_symbol(d % l, l) == 1


fams = {'franel4': (6, -64, 1), 'cooper7': (13, -27, 1), 'AZ': (14, 192, -3)}
# family, z, d(tau_z), D_z of the series, fitted W_z as (u, v, w) = (u + v sqrt m)/w or rational support, norm
S = [('franel4', F(-1, 20), -4, -4, (2, 1, 1)), ('franel4', F(1, 36), -120, -15, (1, 1, 2)),
     ('franel4', F(1, 196), -280, -7, (1, 1, 2)), ('franel4', F(1, 1296), -520, -8, (1, 1, 1)),
     ('franel4', F(1, 5776), -760, -95, (7787, -261, 1)), ('cooper7', F(1, 125), -112, -4, (2, 1, 1)),
     ('AZ', F(1, 36), -360, -3, None), ('AZ', F(1, 144), -792, -3, None), ('AZ', F(1, 2916), -2088, -3, None)]
out = []
for f, z, d, Dz, W in S:
    a, c, Dfam = fams[f]
    P = 1 - 2 * a * z + c * z * z
    mz = sqf(Dfam * d * P)
    mfit = 1 if W is None else sqf(Dz)
    if W is None:
        supp = [2, 3]
    else:
        u, v, w = W
        N = F(u * u - mfit * v * v, w * w)
        supp = sorted(factorint(abs(N.numerator)).keys())
    out.append(dict(family=f, z=str(z), P_sqclass=sqf(P), d_tau=d, m_z=mz, field_of_W=mfit, match=(mz == mfit),
                    old_m=sqf(Dfam * Dz * P), W=None if W is None else f'({W[0]}{W[1]:+d}sqrt({mfit}))/{W[2]}',
                    support=supp, support_split=all(splits(mz, l) for l in supp) if mz != 1 else 'Q'))
rows = [eval(l) for l in open('data/anomalous/outside/chain/C_vs_X.txt')]
k5 = [r for r in rows if r[1] == 5]
ok = sum((X - blog(7787, -261, 1, -95, p)[1]) % p == 0 for p, k, dg, C, X, R in k5)
res = dict(series=out, all_match=all(o['match'] for o in out), x5776=dict(pairs=len(k5), X_eq_bW=ok))
json.dump(res, open('data/anomalous/outside/chain/field.json', 'w'), indent=1)
for o in out: print(o)
print('all_match', res['all_match'], '1/5776:', res['x5776'])
