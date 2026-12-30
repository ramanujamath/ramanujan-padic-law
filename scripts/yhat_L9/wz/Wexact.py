from fractions import Fraction as Fr
from math import comb
import sympy as sp
a, b, c = 9, 3, 27
N = 60
s = [Fr(0), Fr(1, 2)]
for n in range(2, N):
    s.append(((a*n*n - a*n + b)*s[n-1] - c*(n-1)**2*s[n-2])/(n*n))
def W(h): return sum((2+7*k)*comb(h, k)*Fr(2, 27)**k*s[k] for k in range(h+1))
H = lambda n: sum(Fr(1, i) for i in range(1, n+1))
for h in range(1, 16):
    d = W(h) - H(h)/4
    print(h, 2*h+1, sp.factorint(d.numerator) if d else 0, '/', sp.factorint(d.denominator))
