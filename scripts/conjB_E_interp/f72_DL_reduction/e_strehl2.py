"""Round 38 for (17,6,72) (E): rem:ePS in sec/digits.tex.
 (1) with a=b+c, t=(b+c)/2: sum_{k=j}^m W(m,k;a,b,c) C(k+b,j+b)C(k+c,j+c)C(2j+b+c,k+t) = W(m,j;a,b,c)^2 (1+b)_j(1+c)_j/(1+t)_j^2 (exact, sample b,c);
 (2) D_k=sum_j C(k,j)^2 C(2j,k)(H_k-H_j) is not a rational combination of F'_k, f_k H_k, f_k for k<=9."""
from fractions import Fraction as Fr
from math import comb
import sympy as sp
def poch(x, n):
    r = Fr(1)
    if n >= 0:
        for i in range(n): r *= x + i
        return r
    for i in range(1, -n + 1): r *= x - i
    return 1 / r
def gb(n, nsh, k, ksh): return poch(1 + nsh, n) / (poch(1 + ksh, k) * poch(1 + nsh - ksh, n - k))
def W(m, k, a, b, c): return poch(1 + a, m + k) / (poch(1, m - k) * poch(1 + b, k) * poch(1 + c, k))
ok = True
for b, c in ((Fr(1, 7), Fr(2, 11)), (Fr(3, 5), Fr(-1, 9))):
    a = b + c; t = a / 2
    for j in range(0, 5):
        for m in range(j, j + 6):
            S = sum(W(m, k, a, b, c) * gb(k, b, j, b) * gb(k, c, j, c) * gb(2 * j, a, k, t) for k in range(j, m + 1))
            ok &= S == W(m, j, a, b, c)**2 * poch(1 + b, j) * poch(1 + c, j) / poch(1 + t, j)**2
H = lambda n: sum(Fr(1, i) for i in range(1, n + 1))
rows = []
for k in range(1, 10):
    D = sum(comb(k, j)**2 * comb(2 * j, k) * (H(k) - H(j)) for j in range(k + 1))
    F = sum(comb(k, bb)**3 * (H(k) - H(bb)) for bb in range(k + 1)); f = sum(comb(k, bb)**3 for bb in range(k + 1))
    rows.append((D, F, f * H(k), f))
M = sp.Matrix([[sp.Rational(r[1]), sp.Rational(r[2]), sp.Rational(r[3])] for r in rows]); v = sp.Matrix([sp.Rational(r[0]) for r in rows])
print('e_strehl2.py: (1) two-parameter symmetric Strehl identity exact: %s; (2) D_k not a combination: %s' % (ok, sp.linsolve((M, v)) == sp.EmptySet))
