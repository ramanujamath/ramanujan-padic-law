"""Term-by-term form of the Eisenstein side at l >= 5 for the five class-number-four series (Lemma lem:P3h4eis).
For every admissible p < PMAX and every y with y^2 < d p^2, the term of S_z(p) (closed_big.py) at a prime l >= 5 is
    (y/(2d)) * 4 * c*_l(d p^2 - y^2) * (4/3 if p | y else 1)   if y = 2 mod 3,   and 0 otherwise,
with c*_l(n) = (a+1)/2 rho(n'/l^a) (a = ord_l n odd), 0 (a even), n' the prime-to-3 part, rho(k) = sum_{e|k} chi_{-3}(e).
Also checks: P(z)/d_F is a rational square (so eps_p = 1 for admissible p), the 3-adic facts used in the proof
(a_1 = 1 mod 3, chi_3(N alpha) = -1 for the choice sqrt(d) = 1 mod 3 at v_+ and alpha unit = 1 mod 3 at v_-), and
K_z Phi*_l(z,1) = ord_l W_z for l in {5, 11} dividing den(z), with K_z = -2 gamma_z / d_F."""
import os, sys, json, math, runpy
from fractions import Fraction as Fr
from sympy import factorint, sqrt_mod
HERE = os.path.dirname(os.path.abspath(__file__))
G = runpy.run_path(os.path.join(HERE, 'gz_formula.py'), run_name='lib')
CB = runpy.run_path(os.path.join(HERE, '..', 'p3_threeD', 'closed_big.py'), run_name='lib')
E = G['E']
def issq(x):
    x = Fr(x); return x >= 0 and math.isqrt(x.numerator) ** 2 == x.numerator and math.isqrt(x.denominator) ** 2 == x.denominator
def chi3unit(x):     # chi_3 of the unit part of a 3-adic rational
    x = Fr(x)
    n, dd = x.numerator, x.denominator
    while n % 3 == 0: n //= 3
    while dd % 3 == 0: dd //= 3
    return 1 if (n * dd) % 3 == 1 else -1
out = {'checks': {}, 'termwise': {}}
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 100
for z in E['SER']:
    C = CB['Closed'](z); d = C.d; g = E['SER'][z][2]; zz = Fr(z); P = 1 - 40 * zz + 144 * zz * zz
    K = -2 * g / d
    # alpha at v_-: sqrt(d) -> s with s = -1 mod 3 (s = 1 mod 3 at v_+); alpha = 1/2 + a1 sqrt(d)
    a1 = C.a1
    out['checks'][z] = {'P/d square': issq(P / d), 'a1 mod 3': (a1.numerator * pow(a1.denominator, -1, 3)) % 3,
                        'chi3(N alpha)': chi3unit(C.Na), 'K': str(K)}
    nbad = 0; nterms = 0
    for p in E['admissible'](z, PMAX):
        for y in range(-math.isqrt(d * p * p), math.isqrt(d * p * p) + 1):
            if y * y >= d * p * p: continue
            l0, v = C.term(p, y)
            n = d * p * p - y * y
            for l in factorint(n):
                if l < 5: continue
                pred = Fr(0)
                if y % 3 == 2 and l % 3 == 2:
                    pred = Fr(y, 2 * d) * 4 * G['c_l'](n, l) * (Fr(4, 3) if y % p == 0 else 1)
                got = v if (l0 == l and v) else Fr(0)
                nterms += 1
                if got != pred: nbad += 1; print('MISMATCH', z, p, y, l, got, pred)
    out['termwise'][z] = {'terms': nterms, 'mismatches': nbad}
    for l in (5, 11):
        if Fr(z).denominator % l == 0:
            out['checks'][z][f'K Phi*_{l}(1)'] = str(K * G['Phi'](z, 1).get(l, 0))
    print(z, out['checks'][z], out['termwise'][z], flush=True)
json.dump(out, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'p3_threeD', 'eis_termwise.json'), 'w'), indent=1)
