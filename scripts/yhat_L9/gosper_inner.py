"""Is M -> (BM+B-A) x^M M!^2/(2M+1)! binom(M,j) 3^(M-j) Gosper-summable (for fixed j)?
Fit S(n)/t(n) = P(n)/Q(n) (deg <= d) with S(n)=sum_{M=j}^{n-1} t(M) + C, C free."""
from fractions import Fraction as Fr
from math import comb, factorial
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from telescope_search import solve

def t(M, j, x, A, B):
    return Fr((B*M + B - A) * factorial(M)**2 * comb(M, j) * 3**(M-j), factorial(2*M+1)) * x**M

def test(j, x, A, B, d):
    rows = []
    S = Fr(0)
    vals = []
    for n in range(j, j + 4*d + 14):
        vals.append((n, S, t(n, j, x, A, B)))
        S += t(n, j, x, A, B)
    # unknowns: p_0..p_d, q_0..q_d (q_d fixed 1?), C ; equation: (S+C) Q(n) = P(n) t(n)
    for n, S, tn in vals:
        co = [-(Fr(n)**i)*tn for i in range(d+1)] + [S*Fr(n)**i for i in range(d)] + [Fr(n)**i for i in range(d+1)]
        # unknown C*Q(n): introduce c_i = C*q_i (bilinear) -> treat C*Q as separate poly R(n)
        rows.append((co, -S*Fr(n)**d))
    return solve(rows)

for name, x, A, B in [('L9 -1/54', Fr(-2), 2, 7), ('L9 -1/243', Fr(-9), 26, 133)]:
    for j in range(0, 4):
        for d in range(1, 6):
            s = test(j, x, A, B, d)
            if s is not None:
                print(name, 'j', j, 'deg', d, 'summable'); break
        else:
            print(name, 'j', j, 'not summable up to deg 5')
