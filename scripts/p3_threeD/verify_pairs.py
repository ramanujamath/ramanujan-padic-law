"""The six identified relations of obs:P3support for 3 | D_z, from the Eisenstein-side formulas (exact arithmetic).

p log Y_{z,p} = A_z(p) - 2 p log W_z with
  1/54:        A(n) = -S_u^odd(n) + S_w^odd(n) - a_n log 2                       (closed54.py)
  five others: A(n) = gamma_z (S^odd_z(n) + S^(2)_z(n)/2), gamma_z fixed at n = 1   (closed_big.py)
The prediction is compared, coefficient by coefficient, with the relation found by lindep (data/anomalous/p3_kummer_support.json;
7 log Y_{1/54,7} from the text of obs:P3support).  Writes data/anomalous/p3_threeD/verify_pairs.json.
"""
import json, os, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
C54 = runpy.run_path(os.path.join(HERE, 'closed54.py'), run_name='lib')
an = C54['an_644'](100)
W = {'1/54': {2: Fr(-1), 3: Fr(1, 2)}, '-1/108': {2: Fr(-2), 3: Fr(2)}, '1/324': {2: Fr(-2), 3: Fr(1)},
     '-1/2700': {2: Fr(-2), 3: Fr(-4), 5: Fr(4)}, '-1/24300': {2: Fr(10), 3: Fr(6), 5: Fr(-8)}}
sup = {(d['z'], d['p']): {int(k[1:]): Fr(v) for k, v in d['p_logY'].items()}
       for d in json.load(open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_kummer_support.json')))['pairs']}
sup[('1/54', 7)] = {2: Fr(30), 3: Fr(11), 5: Fr(10), 11: Fr(-16)}
cmp = json.load(open(os.path.join(D, 'closed_big.json')))
CB = runpy.run_path(os.path.join(HERE, 'closed_big.py'), run_name='lib')

def A_formula(z, n):
    if z == '1/54':
        Su, Sw = C54['S'](n)
        out = {l: -v for l, v in Su.items()}
        for l, v in Sw.items(): out[l] = out.get(l, 0) + v
        out[2] = out.get(2, 0) - an[n]
        return out
    Cl = CB['Closed'](z)
    S = Cl.S(n)
    g = Fr(cmp[z]['gamma'])
    return {l: g * (v / 2 if l == 2 else v) for l, v in S.items()}

rows = []
for (z, p) in [('1/54', 7), ('1/54', 13), ('-1/108', 19), ('1/324', 31), ('-1/2700', 31), ('-1/24300', 43)]:
    A = A_formula(z, p)
    pred = dict(A)
    for l, e in W[z].items(): pred[l] = pred.get(l, 0) - 2 * p * e
    pred = {l: v for l, v in pred.items() if v != 0}
    obs = {l: v for l, v in sup[(z, p)].items() if v != 0}
    rows.append({'z': z, 'p': p, 'predicted': {str(l): str(v) for l, v in sorted(pred.items())},
                 'identified': {str(l): str(v) for l, v in sorted(obs.items())}, 'match': pred == obs})
    print(z, p, pred == obs, flush=True)
json.dump(rows, open(os.path.join(D, 'verify_pairs.json'), 'w'), indent=1)
