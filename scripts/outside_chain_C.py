"""Summarize data/anomalous/outside/chain/C_vs_X.txt (from scripts/outside_chain_C.gp).

Checks, for the nine Franel^4 / Cooper 7 / AZ series:
  (i)   deg Q_p <= p-2 (no violation),
  (ii)  X_p == r_p mod p wherever the fit r_p is defined,
  (iii) lambda * C == eta_p * X_p mod p with eta_p = chi_fam(p) * (P(z)/p),
        lambda = -6 (Franel^4), -3 (Cooper 7), 18 (AZ), chi_fam = 1, 1, chi_{-3}.
Writes data/anomalous/outside/chain/C_summary.json.
"""
import json
from fractions import Fraction as Fr
from sympy import jacobi_symbol

rows = [eval(l) for l in open('data/anomalous/outside/chain/C_vs_X.txt')]
Z = {1: Fr(-1, 20), 2: Fr(1, 36), 3: Fr(1, 196), 4: Fr(1, 1296), 5: Fr(1, 5776),
     6: Fr(1, 125), 7: Fr(1, 36), 8: Fr(1, 144), 9: Fr(1, 2916)}
fam = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 6: 1, 7: 2, 8: 2, 9: 2}
names = ['franel4', 'cooper7', 'AZ(14,6,192,-12)']
abcd = [(6, 2, -64, 4), (13, 4, -27, 3), (14, 6, 192, -12)]
lam = [-6, -3, 18]


def chi_fam(f, p):
    return 1 if f < 2 else jacobi_symbol(-3 % p, p)


def leg(fr, p):
    return jacobi_symbol((fr.numerator * fr.denominator) % p, p)


out = {'rows': len(rows), 'deg_violations': [r for r in rows if r[2] != -1],
       'series': {}}
for k in range(1, 10):
    f = fam[k]
    a, b, c, d = abcd[f]
    z = Z[k]
    Pz = 1 - 2 * a * z + c * z * z
    rr = [r for r in rows if r[1] == k]
    nX = nXr = nC = 0
    failX, failC, neg = [], [], 0
    for p, _, dg, C, X, R in rr:
        if X % p == 0 and C % p == 0:
            pass
        eta = chi_fam(f, p) * leg(Pz, p)
        nC += 1
        if (lam[f] * C - eta * X) % p:
            failC.append(p)
        if eta == -1:
            neg += 1
        if R >= 0:  # r_p from fit_cm.json; for 1/5776 from p2_quadsub_summary.json (W = 7787 - 261 sqrt(-95))
            nXr += 1
            if (X - R) % p:
                failX.append(p)
    out['series'][f'{names[f]} z={z}'] = {
        'pairs': nC, 'lambda': lam[f], 'fail_lambdaC_eq_etaX': failC,
        'eta_minus_one': neg, 'pairs_with_r_p': nXr, 'fail_X_eq_r': failX}
tot = sum(v['pairs'] for v in out['series'].values())
out['total_pairs'] = tot
out['total_failures'] = sum(len(v['fail_lambdaC_eq_etaX']) + len(v['fail_X_eq_r'])
                            for v in out['series'].values())
json.dump(out, open('data/anomalous/outside/chain/C_summary.json', 'w'), indent=1, default=str)
print(json.dumps({k: v for k, v in out.items() if k != 'series'}, default=str))
for s, v in out['series'].items():
    print(s, v)
