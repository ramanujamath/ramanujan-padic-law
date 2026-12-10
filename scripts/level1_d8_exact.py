"""Level 1, d = 8: check the exact statements of Theorem thm:d8 in notes/level1_construction.tex.

(1) R(h1)(i sqrt2) = sqrt(10)/24 * L(2, chi_-20)
(2) c' = -(25/3) z A R(h1)(tau0) / (sqrt(1-z) L(2,chi)) = -15/2 exactly, for z = 27/125, A = 28
(3) the law at p = 211 with c = -15/2 (from data/level1_law_check_211_3000.json)

R(h1)(tau0) is read from data/level1_deltaX.json (45 digits, regulator X = R(h1)).
"""
import json, os
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 50
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')

L2 = mp.fsum(int(sp.kronecker_symbol(-20, a)) * mp.zeta(2, mp.mpf(a) / 20) for a in range(1, 21)) / 400
X = mp.mpf(json.load(open(os.path.join(data, 'level1_deltaX.json')))['8']['X'])
pred = mp.sqrt(10) / 24 * L2
print('(1) R(h1)(i sqrt2) =', mp.nstr(X, 40))
print('    sqrt10/24 L2   =', mp.nstr(pred, 40), '  diff', mp.nstr(X - pred, 3))

# exact symbolic evaluation of c' given (1)
s5, s2 = sp.sqrt(5), sp.sqrt(2)
z, A = sp.Rational(27, 125), 28
Lsym = sp.Symbol('L', positive=True)
cprime = sp.nsimplify(-sp.Rational(25, 3) * z * A * (sp.sqrt(10) / 24 * Lsym) / (sp.sqrt(1 - z) * Lsym))
print("(2) c' =", sp.simplify(cprime))

chk = json.load(open(os.path.join(data, 'level1_law_check_211_3000.json')))
row = chk.get('8') or chk.get(8)
print('(3) d=8, law with c=-15/2 at 211 <= p < 3000:', {k: row[k] for k in ('holds', 'fails') if k in row})
ok = abs(X - pred) < mp.mpf(10) ** -40 and sp.simplify(cprime + sp.Rational(15, 2)) == 0
print('PASS' if ok else 'FAIL')
