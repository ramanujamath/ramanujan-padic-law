"""Compare the big-CM coefficient sums of bigcm.py with the archimedean values of arch.py (Observation obs:P3bigE).

For z in the five series with h(D_z) = 4, with S_z(n) = S^odd_z(n) + S^(2)_z(n) (the part with Diff above 2 is the
coefficient of log 2), test
    A_z(n) = gamma_z S^odd_z(n) + C_z a_n(6.4.a.a) log 2,
with gamma_z and C_z fixed at n = 1, and record S^(2)_z(n) / (a_n log 2).
Reads data/anomalous/p3_threeD/eis_<z>.jsonl and arch_<z>.jsonl; writes compare_big.json.
"""
import json, os, sys, math
from fractions import Fraction as Fr
from mpmath import mp, mpf, log
mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD')
sys.path.insert(0, HERE)
import runpy
an = runpy.run_path(os.path.join(HERE, 'closed54.py'), run_name='lib')['an_644'](200)

def load(fn):
    out = {}
    if not os.path.exists(fn): return out
    for line in open(fn):
        if line.startswith('{') and '"n"' in line:
            d = json.loads(line); out[d['n']] = d
    return out

res = {}
for z in ['-1/108', '1/324', '-1/2700', '-1/24300', '1/39204']:
    f = z.replace('/', '_')
    E = load(os.path.join(D, f'eis_{f}.jsonl')); A = load(os.path.join(D, f'arch_{f}.jsonl'))
    if 1 not in E or 1 not in A: continue
    S = {n: {int(l): Fr(v) for l, v in d['S'].items()} for n, d in E.items()}
    L = lambda dct: sum(mpf(v.numerator) / v.denominator * log(l) for l, v in dct.items())
    odd1 = {l: v for l, v in S[1].items() if l != 2}
    A1 = mpf(A[1]['A'])
    # gamma from the odd part at n = 1 (rational: ratio of a coefficient), C from the 2-part
    W = {'-1/108': {2: -2, 3: 2}, '1/324': {2: -2, 3: 1}, '-1/2700': {2: -2, 3: -4, 5: 4}, '-1/24300': {2: 10, 3: 6, 5: -8},
         '1/39204': {2: 2, 3: Fr(-5, 2), 11: Fr(1, 2)}}[z]
    l0 = sorted(odd1)[0]; gamma = Fr(W[l0]) / odd1[l0]
    assert all(gamma * odd1.get(l, 0) == Fr(W.get(l, 0)) for l in set(odd1) | set(W) if l != 2), (z, gamma, odd1, W)
    C = Fr(W[2]) - gamma * S[1].get(2, 0) * 0     # odd part has no log 2
    C = Fr(W[2])                                    # A(1) = log W: its 2-part is C a_1
    rows = []
    for n in sorted(set(S) & set(A)):
        pred = gamma * L({l: v for l, v in S[n].items() if l != 2}) + C * an[n] * log(2)
        diff = abs(mpf(A[n]['A']) - pred)
        two = S[n].get(2, Fr(0))
        rows.append({'n': n, 'digits': 99 if diff == 0 else int(-math.log10(float(diff))),
                     'S2_over_an': str(two / an[n]) if an[n] else None})
    res[z] = {'gamma': str(gamma), 'C': str(C), 'rows': rows,
              'min_digits': min(r['digits'] for r in rows), 'n_tested': len(rows),
              'S2_over_an_values': sorted(set(r['S2_over_an'] for r in rows))}
    print(z, 'gamma', gamma, 'C', C, 'n tested', len(rows), 'min digits', res[z]['min_digits'], 'S2/a_n', res[z]['S2_over_an_values'], flush=True)
json.dump(res, open(os.path.join(D, 'compare_big.json'), 'w'), indent=1)
