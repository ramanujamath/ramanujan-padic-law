"""Round 32 for (17,6,72) (E): closed forms of the Lucas laws, prop:sigAjp and rem:Elawclosed in sec/digits.tex.
 (1) exact, 1<=j<=J1: kappa_j (prop:sigAjp(1)) = -(8/3) j^3 sigma_j + (28/3) j^3 sigma_{j-1};
 (2) exact, 1<=j<=J2: with c_i = c_i^{(j)} = (-1)^i C(j+i,i) C(j-1,i),
     j^2 sum_{i<j} c_i (g_i - g_{i+1}) = 6 j^2 sum_{i<j} c_i^2 - 3 sum_{i<j} (2i+1) c_i^2,
     which is equivalent to d_j = (7/18) j^2 (4 g_{j-1} - g_j) for the d_j of prop:sigAjp(2);
 (3) exact, 1<=j<=40: d_j from the triangular system equals the closed form;
 (4) mod p^4, p=11,13,17, all 1<=j<p: p A_{jp} == A_j + (7/18)j^2(4g_{j-1}-g_j)p^3B, p^2 sigma_{jp} == the 6A law,
     and p^3 S_{jp} == S_j + ((7/18)j^2(4s_{j-1}-s_j) - 7/36) p^3B (s = signed second solution).
 (5) symbolic: prop:Elawclosed(4), the eps-part of the block relation vanishes identically.
Usage: python3 laws_closed.py J1 J2"""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import elawj_core as C
from f72_DL_fast import bmod
J1 = int(sys.argv[1]) if len(sys.argv) > 1 else 60
J2 = int(sys.argv[2]) if len(sys.argv) > 2 else 400
g, s, A, S, E, sig = C.small(J1)
ok1 = all(8 * C.sigcoef(j, sig) == -Fr(8, 3) * j**3 * sig[j] + Fr(28, 3) * j**3 * sig[j - 1] for j in range(1, J1 + 1))
print('(1) kappa_j closed form, j<=%d: %s' % (J1, ok1))
f = [1, 2]
for k in range(2, J2 + 2): f.append(((7 * k * k - 7 * k + 2) * f[k - 1] + 8 * (k - 1)**2 * f[k - 2]) // (k * k))
gi = [(-1)**k * f[k] for k in range(J2 + 2)]
ok2 = True
for j in range(1, J2 + 1):
    c = [(-1)**i * comb(j + i, i) * comb(j - 1, i) for i in range(j)]
    ok2 &= j * j * sum(c[i] * (gi[i] - gi[i + 1]) for i in range(j)) == 6 * j * j * sum(x * x for x in c) - 3 * sum((2 * i + 1) * c[i]**2 for i in range(j))
print('(2) identity, j<=%d: %s' % (J2, ok2))
d = C.dvals(40, g if len(g) > 41 else C.small(41)[0])
g41 = C.small(41)[0]
ok3 = all(d[j] == Fr(7, 18) * j * j * (4 * g41[j - 1] - g41[j]) for j in range(1, 41))
print('(3) d_j closed form, j<=40: %s' % ok3)
md = lambda z, Q: z.numerator * pow(z.denominator, -1, Q) % Q
for p in (11, 13, 17):
    B = bmod(p); Q = p**4; eps = p**3 * B
    gp, sp, Ap, Sp, Ep, sgp = C.small(p - 1)
    N = (p - 1) * p
    gg = [Fr(1), Fr(-2)]; ss = [Fr(0), Fr(1)]
    for k in range(2, N + 1):
        gg.append((-(7 * k * k - 7 * k + 2) * gg[k - 1] + 8 * (k - 1)**2 * gg[k - 2]) / k**2)
        ss.append((-(7 * k * k - 7 * k + 2) * ss[k - 1] + 8 * (k - 1)**2 * ss[k - 2]) / k**2)
    AA = Fr(0); SS = Fr(0); o = [True] * 3
    for i in range(1, N + 1):
        AA += gg[i - 1] / i; SS += ss[i - 1] / i
        if i % p == 0:
            j = i // p
            o[0] &= (md(p * AA, Q) - md(Ap[j] + Fr(7, 18) * j * j * (4 * gp[j - 1] - gp[j]) * eps, Q)) % Q == 0
            o[1] &= (md(p * p * ss[i], Q) - md((1 - Fr(j**3, 3) * eps) * sp[j] - Fr(7, 6) * j**3 * eps * sp[j - 1], Q)) % Q == 0
            o[2] &= (md(p**3 * SS, Q) - md(Sp[j] + (Fr(7, 18) * j * j * (4 * sp[j - 1] - sp[j]) - Fr(7, 36)) * eps, Q)) % Q == 0
    print('(4) p=%d, all j<p: A-law %s, sigma-law %s, S-law %s' % (p, *o))
# (5) symbolic: the block relation g_{jp}(S_{jp}-S_{(j-1)p}) = s_{jp}(A_{jp}-A_{(j-1)p}) + (-1)^j 8^{jp-1}Psi_p(jp)/(jp)^3,
#     eps-part with all closed forms, vanishes identically in j (prop:Elawclosed(4)).
from sympy import symbols, Rational as Rq, together, factor
jj, x0, x1, y0, y1 = symbols('j x0 x1 y0 y1')
x_2 = (jj**2 * x1 + (7 * jj**2 - 7 * jj + 2) * x0) / (8 * (jj - 1)**2); y_2 = (jj**2 * y1 + (7 * jj**2 - 7 * jj + 2) * y0) / (8 * (jj - 1)**2)
Wc = jj**2 * (y1 * x0 - x1 * y0)
aL = lambda J, a1, a0: Rq(7, 18) * J**2 * (4 * a1 - a0); sL = lambda J, b1, b0: Rq(7, 18) * J**2 * (4 * b1 - b0) - Rq(7, 36)
expr = (x1 * (sL(jj, y0, y1) - sL(jj - 1, y_2, y0)) + (-Rq(1, 3) * jj**3 * x1 - Rq(7, 6) * jj**3 * x0) * y0 / jj
        - y1 * (aL(jj, x0, x1) - aL(jj - 1, x_2, x0)) - (-Rq(1, 3) * jj**3 * y1 - Rq(7, 6) * jj**3 * y0) * x0 / jj
        + Wc / jj**3 * (Rq(7, 12) * jj**2 + jj**3 / 4))
print('(5) block relation, eps-part with closed forms, identically zero:', factor(together(expr)) == 0)
