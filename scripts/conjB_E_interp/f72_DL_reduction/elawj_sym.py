"""Round 31 (cor:Elawj): the chain of elawj.py over Q with eps = p^3 B_{p-3}, eps^2 = 0. Every input is c + eps*d with
rationals depending on j only, so the case j of the v^3 law (given (b)) is the identity D_j = L_j between the eps-parts.
This script checks D_j = L_j exactly for 1 <= j <= J.  Usage: python3 elawj_sym.py J"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
J = int(sys.argv[1]) if len(sys.argv) > 1 else 40
import elawj_core as C
g, s, A, S, E, sig = C.small(J)
d = C.dvals(J, g)
class D:
    def __init__(s_, a, b=Fr(0)): s_.a = Fr(a); s_.b = Fr(b)
    def __add__(s_, o): o = o if isinstance(o, D) else D(o); return D(s_.a + o.a, s_.b + o.b)
    __radd__ = __add__
    def __sub__(s_, o): o = o if isinstance(o, D) else D(o); return D(s_.a - o.a, s_.b - o.b)
    def __mul__(s_, o): o = o if isinstance(o, D) else D(o); return D(s_.a * o.a, s_.a * o.b + s_.b * o.a)
    __rmul__ = __mul__
    def inv(s_): return D(1 / s_.a, -s_.b / s_.a**2)
f = lambda k: sum(comb(k, i)**3 for i in range(k + 1))
pA = {0: D(0)}; p3S = {0: D(0)}; ok = True; bad = []
for j in range(1, J + 1):
    sg = 1 if (j - 1) % 2 == 0 else -1
    p2s = D(sg * sig[j], sg * C.sigcoef(j, sig))
    fjp = D(f(j), -Fr(j**3, 3) * f(j) + Fr(7, 6) * j**3 * f(j - 1)); gjp = fjp * ((-1)**j)
    psi_term = D(-(-1)**j * Fr(8**j, j**3), -(-1)**j * Fr(8**j, j**3) * (Fr(7, 12) * j * j + Fr(j**3, 4)))
    pred = 8 * p2s * pA[j - 1] - 8 * gjp * p3S[j - 1] + psi_term
    law = D(E[j], -Fr(j**3, 3) * E[j] - Fr(7, 6) * j**3 * E[j - 1] + Fr(14, 9) * (g[j] - (-8)**j))
    if not (pred.a == law.a and pred.b == law.b): ok = False; bad.append(j)
    pA[j] = D(A[j], d[j])
    p3S[j] = (p2s * pA[j] - law * Fr(1, 8)) * gjp.inv()
print('identity D_j = L_j (and the constant parts) for 1<=j<=%d: %s %s' % (J, ok, bad))
