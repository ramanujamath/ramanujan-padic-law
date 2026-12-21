"""Round 3 of the conj:P3 thread: a Gross-Zagier-type closed form for the Gross-Zagier numbers Y_{z,p} of the
conductor-p translates (sec/cycles.tex, conj:P3GZ), for the two (10,3,9) series whose CM discriminant D is prime to 3
and of class number one: z = -1/12 (D = -4, B = 8) and z = 1/100 (D = -8, B = 16).

For a negative discriminant d with 3 not dividing d put, for every prime l,
    Phi_l(d) = -2 K_z * sum_{x even, 0 < x^2 < 3|d|} chi_{-3}(x/2) * x * c_l((3|d| - x^2)/4),
    c_l(m)   = sum_{n | m} eps(m/n) ord_l(n)                 (the coefficient of log l in Gross-Zagier's log F(m)),
with eps the genus character of Gross-Zagier for (d1, d2) = (-3, d): eps(q) = chi_{-3}(q) for q != 3, eps(3) = chi_d(3),
and K_z = 6Bz / (s(tau_z) sqrt(3|D|)) (K = -1/2 for -1/12, K = 1/4 for 1/100).  The closed form is
    Phi_l(D) = ord_l W_z,          Phi_l(D p^2) = p * ord_l(W_z^{eps_p} Y_{z,p})   for every prime l (eps_p = (P(z)/p)).
Modes:
  python3 p3_gz_closed.py check            compare with the four relations p log Y identified at the real place
  python3 p3_gz_closed.py predict z p      print p log Y_{z,p} predicted by the closed form (json, for the p-adic check)
  python3 p3_gz_closed.py padic z pmax     for every admissible p < pmax: C/T0 mod p^2 from p3_kummer_padic_check.py
                                           against the prediction 1 - p + eps_p log_p Y / log_p W (one json line per p)
  python3 p3_gz_closed.py collect f1 f2..  write data/anomalous/p3_gz_closed.json from 'check' and the padic outputs
"""
import sys, json
from fractions import Fraction as F
from sympy import factorint, jacobi_symbol

SER = {'-1/12': {'D': -4, 'B': 8, 'K': F(-1, 2), 'W': {2: 2}},
       '1/100': {'D': -8, 'B': 16, 'K': F(1, 4), 'W': {2: 2, 5: -1}}}

def kron(d, q):
    if q == 2: return 0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1)
    return int(jacobi_symbol(d % q, q))

def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)

def eps(q, d):
    return kron(-3, q) if q != 3 else kron(d, 3)

def c_l(m, l, d):
    f = factorint(m); a = f.get(l, 0)
    if a == 0: return 0
    el = eps(l, d)
    out = sum(i * el ** (a - i) for i in range(a + 1))
    for q, e in f.items():
        if q != l:
            eq = eps(q, d); out *= sum(eq ** j for j in range(e + 1))
    return out

def Phi(z, d):
    """{l: Phi_l(d)} for all l with Phi_l(d) != 0"""
    K = SER[z]['K']; N = 3 * abs(d); out = {}
    assert d % 3 != 0
    x = 2
    while x * x < N:
        if (N - x * x) % 4 == 0 and chi3(x // 2):
            m = (N - x * x) // 4
            for l in factorint(m):
                c = c_l(m, l, d)
                if c: out[l] = out.get(l, 0) + (-2 * K) * chi3(x // 2) * x * c
        x += 2
    return {l: v for l, v in sorted(out.items()) if v != 0}

def eps_p(z, p):
    zf = F(z); P = 1 - 40 * zf + 144 * zf * zf
    return kron(P.numerator * P.denominator, p)

def predict(z, p):
    """p log Y_{z,p} = sum c_l log l, from Phi(D p^2) = p ord(W^eps_p Y)"""
    s = SER[z]; ph = Phi(z, s['D'] * p * p)
    e = eps_p(z, p)
    rel = {l: v - e * p * s['W'].get(l, 0) for l, v in ph.items()}
    for l in s['W']: rel.setdefault(l, -e * p * s['W'][l])
    return {l: int(v) for l, v in sorted(rel.items()) if v != 0}

def ident():
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    sup = json.load(open(os.path.join(here, '..', 'data', 'anomalous', 'p3_kummer_support.json')))['pairs']
    res = []
    for d in sup:
        if d['z'] not in SER: continue
        pl = d['p_logY'] if isinstance(d['p_logY'], dict) else eval(d['p_logY'])
        obs = {int(k[1:]): int(v) for k, v in pl.items() if int(v) != 0}
        pr = predict(d['z'], d['p'])
        res.append({'z': d['z'], 'p': d['p'], 'observed': {str(k): v for k, v in obs.items()},
                    'predicted': {str(k): v for k, v in pr.items()}, 'match': pr == obs})
    return res

if __name__ == '__main__':
    if sys.argv[1] == 'check':
        import os
        here = os.path.dirname(os.path.abspath(__file__))
        sup = json.load(open(os.path.join(here, '..', 'data', 'anomalous', 'p3_kummer_support.json')))['pairs']
        res = []
        for z in SER:
            ph = Phi(z, SER[z]['D']); W = {l: v for l, v in SER[z]['W'].items()}
            print(z, 'Phi(D) =', ph, ' W_z =', W, ph == W)
            for d in sup:
                if d['z'] != z: continue
                pl = d['p_logY'] if isinstance(d['p_logY'], dict) else eval(d['p_logY'])
                obs = {int(k[1:]): int(v) for k, v in pl.items() if int(v) != 0}
                pr = predict(z, d['p'])
                print(z, d['p'], 'primes', len(obs), 'match', pr == obs)
                res.append({'z': z, 'p': d['p'], 'observed': obs, 'predicted': pr, 'match': pr == obs})
        print('all match:', all(r['match'] for r in res))
    elif sys.argv[1] == 'padic':
        import subprocess, os
        from sympy import isprime
        here = os.path.dirname(os.path.abspath(__file__)); z = sys.argv[2]; s = SER[z]
        for p in range(7, int(sys.argv[3])):
            if not isprime(p) or kron(s['D'], p) != 1: continue
            zf = F(z); P = 1 - 40 * zf + 144 * zf * zf
            if any(n % p == 0 for n in [zf.numerator, zf.denominator, P.numerator, P.denominator, s['B']]): continue
            rel = predict(z, p); W = json.dumps({str(l): v for l, v in s['W'].items()})
            out = subprocess.run(['python3', os.path.join(here, 'p3_kummer_padic_check.py'), z, str(s['B']), str(p), W,
                                  json.dumps({str(l): v for l, v in rel.items()})], capture_output=True, text=True).stdout
            d = json.loads(out.strip().splitlines()[-1])
            meas = [v.split(',')[0].strip('[ ') for v in d['measured_C_over_T0 [Q_p part, t-part]']]
            print(json.dumps({'z': z, 'p': p, 'eps_p': d['eps_p'], 'pLogY_predicted': rel, 'predicted': d['predicted'],
                              'measured': meas, 'match': all(m == d['predicted'] for m in meas)}), flush=True)
    elif sys.argv[1] == 'collect':
        import os
        here = os.path.dirname(os.path.abspath(__file__)); rows = []
        for fn in sys.argv[2:]:
            rows += [json.loads(l) for l in open(fn) if l.startswith('{')]
        out = {'description': 'conj:P3GZ (sec/cycles.tex): closed form for p log Y_{z,p}; p-adic check of C/T0 mod p^2',
               'phi_D_equals_W': {z: {str(l): str(v) for l, v in Phi(z, SER[z]['D']).items()} for z in SER},
               'identified_pairs': ident(), 'padic': rows}
        json.dump(out, open(os.path.join(here, '..', 'data', 'anomalous', 'p3_gz_closed.json'), 'w'), indent=1)
    elif sys.argv[1] == 'predict':
        print(json.dumps({str(l): v for l, v in predict(sys.argv[2], int(sys.argv[3])).items()}))
