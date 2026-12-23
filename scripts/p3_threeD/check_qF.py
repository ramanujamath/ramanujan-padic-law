"""Check of the local factor at the prime q_F >= 5 ramified in F (Lemma lem:P3locqF): for -1/108 (q = 7) and 1/324 (q = 5)
count W_q(X) directly (L_q modulo q^2, 4-dimensional, as for p = 2 in bigcm.py) and compare with the rule
    W_q(X) = (1 - chi X/q) sum_{j=0}^{k} (chi X)^j,  k = ord_v(delta lambda) = ord_q(N lambda) + 1,  chi = (-3/q),
(the factor 1 - chi X/q comes from the level k = 0, where the condition Q_alpha(y) - lambda in d^{-1} is empty; its value
1 - chi/q at X = 1 is a constant and goes into the overall constant)
(delta = sqrt d_F) for every lambda = m/2 + b sqrt d_F with ord_v(delta lambda) <= 1 (the count modulo q^2 determines
the coefficients of X^0, X^1, X^2), m = 1, 3, ..., 11, and b in (1/(2 d_F)) Z (the lambda that occur).
Usage: python3 check_qF.py z
"""
import sys, os, json, runpy
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))

def normform_check():
    def count(q, chi, k, mu):
        M = q**k; c = 0
        n = next(r for r in range(2, q) if pow(r, (q - 1) // 2, q) == q - 1) if chi == -1 else None
        for x in range(M):
            for y in range(M):
                v = x * y if chi == 1 else x * x - n * y * y
                if (v - mu) % M == 0: c += 1
        return c
    ok = True; rows = []
    for q, chi in ((3, -1), (5, -1), (7, 1), (7, -1), (5, 1)):
        for a in range(3):
            for unit in (1, 2):
                mu = q**a * unit; K = a + 2
                I = [Fr(1)] + [Fr(q)**k * count(q, chi, k, mu) / Fr(q)**(2 * k) for k in range(1, K + 1)]
                c = [I[0]] + [I[k] - I[k - 1] for k in range(1, K + 1)]
                rule = [Fr(0)] * (a + 3)
                for j in range(a + 1): rule[j] += Fr(chi)**j; rule[j + 1] -= Fr(chi)**(j + 1) / q
                while rule and rule[-1] == 0: rule.pop()
                while c and c[-1] == 0: c.pop()
                rows.append((q, chi, a, unit, c == rule)); ok &= (c == rule)
    print(json.dumps({'normform_rule_ok': ok, 'cases': len(rows)}))
    return ok

if sys.argv[1] == 'normform':
    normform_check(); sys.exit()
sys.argv, z = sys.argv[:1], sys.argv[1]
M = runpy.run_path(os.path.join(HERE, 'bigcm.py'), run_name='lib')
from sympy import legendre_symbol
bk = M['Book'](z); q = bk.qF[0]; bk.e[q] = 2
chi = int(legendre_symbol((-3) % q, q))
ok = bad = 0; skipped = 0
for m in (1, 3, 5, 7, 9, 11):
    for kb in range(-12 * bk.dF, 12 * bk.dF + 1):
        b = Fr(kb, 2 * bk.dF)
        if bk.dF * b * b >= Fr(m, 2)**2: continue
        Nl = Fr(m, 2)**2 - bk.dF * b * b
        k = M['ordp'](Nl, q) + 1
        if k < 0: continue
        W, d, st, c = bk.W_counted(q, (Fr(m, 2), b))
        if k > 1:
            skipped += 1; continue
        base = [Fr(chi)**j for j in range(k + 1)]
        rule = [Fr(0)] * (k + 2)
        for j, x in enumerate(base): rule[j] += x; rule[j + 1] -= chi * x / q
        while len(c) > 1 and c[-1] == 0: c = c[:-1]
        while len(rule) > 1 and rule[-1] == 0: rule = rule[:-1]
        cn = c
        if cn == rule: ok += 1
        else:
            bad += 1
            if bad < 10: print('MISMATCH', m, b, k, cn, rule)
res = {'z': z, 'q': q, 'chi': chi, 'agree': ok, 'disagree': bad, 'skipped_k>1': skipped, 'c0': str(c[0])}
print(json.dumps(res))
os.makedirs(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD'), exist_ok=True)
with open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'check_qF.jsonl'), 'a') as f: f.write(json.dumps(res) + '\n')

# Mode 'normform' (run as: python3 check_qF.py normform): the norm form u N(x) of an unramified quadratic extension of a
# local field with residue field F_q, chi = -1 (inert) or +1 (split), with I_0 = 1 and I_k = q^k #{x mod p^k :
# N(x) = mu mod p^k} / q^{2k}: W(X) = (1 - chi X/q) sum_{j <= a} (chi X)^j, a = ord(mu), checked for q = 3, 5, 7, a <= 2.
