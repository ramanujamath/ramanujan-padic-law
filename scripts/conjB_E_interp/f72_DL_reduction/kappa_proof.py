"""Round 34 for (17,6,72) (E): prop:kappaproof in sec/digits.tex (the sigma law has the f-law shape, for every j).
 (1) Gosper: T(x+1)-T(x) = F(x)Q(x) for T = W F Q, W = x^3/((j-2x)(x^2-jx+j^2)), F(x+1)/F(x) = ((j-x)/(x+1))^3,
     Q(x) = (2/3)j^2 - 2x(j-x) - (4/(3j))(j-x)^3; verified symbolically;
 (2) termwise: (3/2)b_{j,l}Q + 3(H_{j-l}-H_l)Q' + Q''/2 = 2 + (j^2-3l(j-l))b_{j,l} - 6(2l-j)(H_l-H_{j-l}) - 2j^2((j-l)/j)^3 b_{j-1,l},
     with H_l, H_{j-1-l}, H2_l, H2_{j-1-l} as free symbols; verified symbolically;
 (3) numeric: sum_l C(j,l)^3 Q(l) = 0 and sum_l C(j,l)^3 [(3/2)bQ+3(H_{j-l}-H_l)Q'+Q''/2] = 0 for j<=25.
Usage: python3 kappa_proof.py"""
from fractions import Fraction as Fr
from math import comb
from sympy import symbols, Rational as R, cancel, together, expand, simplify
x, j, l, h1, h2, s1, s2 = symbols('x j l h1 h2 s1 s2')
Q = R(2, 3) * j**2 - 2 * x * (j - x) - R(4, 3) * (j - x)**3 / j
W = x**3 / ((j - 2 * x) * (x**2 - j * x + j**2))
print('(1) Gosper certificate W(x+1)F(x+1)Q(x+1)/(F(x)Q(x)) - W(x) - 1 =', cancel(together(W.subs(x, x + 1) * ((j - x) / (x + 1))**3 * Q.subs(x, x + 1) / Q - W - 1)))
Hjl = h2 + 1 / (j - l); H2jl = s2 + 1 / (j - l)**2
bj = s1 + H2jl + 3 * (h1 - Hjl)**2; bj1 = s1 + s2 + 3 * (h1 - h2)**2
Qp = Q.diff(x); Qpp = Qp.diff(x)
A = R(3, 2) * bj * Q.subs(x, l) + 3 * (Hjl - h1) * Qp.subs(x, l) + Qpp.subs(x, l) / 2
K = 2 + (j**2 - 3 * l * (j - l)) * bj - 6 * (2 * l - j) * (h1 - Hjl) - 2 * j**2 * ((j - l) / j)**3 * bj1
print('(2) termwise identity, difference =', simplify(cancel(together(expand(A - K)))))
def H(n, s=1): return sum(Fr(1, t**s) for t in range(1, n + 1))
ok = True
for J in range(1, 26):
    q = lambda X: Fr(2, 3) * J * J - 2 * X * (J - X) - Fr(4, 3 * J) * (J - X)**3
    qp = lambda X: -2 * (J - 2 * X) + Fr(4, J) * (J - X)**2
    qpp = lambda X: 4 - Fr(8, J) * (J - X)
    ok &= sum(comb(J, L)**3 * q(L) for L in range(J + 1)) == 0
    ok &= sum(comb(J, L)**3 * (Fr(3, 2) * (H(L, 2) + H(J - L, 2) + 3 * (H(L) - H(J - L))**2) * q(L) + 3 * (H(J - L) - H(L)) * qp(L) + qpp(L) / 2) for L in range(J + 1)) == 0
print('(3) the eps^0 and eps^2 sums vanish for j<=25:', ok)
