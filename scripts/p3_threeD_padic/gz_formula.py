"""Gross-Zagier type closed form for the exponents at l >= 5 of the five (10,3,9) series with 3 | D_z, h = 4:
   Phi_l(z, p) = K * sum_{y > 0, 3 nmid y, y^2 < d p^2} chi_{-3}(y) y c_l(d p^2 - y^2),
c_l(n) = (a+1)/2 rho(n'/l^a) for a = ord_l n odd and 0 for a even, n' the prime-to-3 part of n,
rho(k) = sum_{e | k} chi_{-3}(e). Compared with gamma_z S_z(p)[l] (cor:P3threeD)."""
import os, sys, json, runpy, math
from fractions import Fraction as Fr
from sympy import factorint, divisors
HERE = os.path.dirname(os.path.abspath(__file__))
E = runpy.run_path(os.path.join(HERE, 'eis_exponents.py'), run_name='lib')
def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
def c_l(n, l):
    while n % 3 == 0: n //= 3
    a = 0; m = n
    while m % l == 0: m //= l; a += 1
    if a == 0: return 0
    # c_l(n) = sum_{e | n} chi(n/e) ord_l(e) = (sum_{i<=a} i chi(l)^{a-i}) * rho(m)
    if a % 2 == 0: return 0               # Gamma_l(x) is empty for a even (rho(m/l) = 0)
    rho = sum(chi3(e) for e in divisors(m))
    return Fr(a + 1, 2) * rho
def Phi(z, p):
    d = E['SER'][z][0] // -12
    out = {}
    for y in range(1, math.isqrt(d * p * p) + 1):
        if y % 3 == 0 or y * y >= d * p * p: continue
        n = d * p * p - y * y
        for l in factorint(n):
            if l < 5 or l % 3 == 1: continue
            c = c_l(n, l)
            if c: out[l] = out.get(l, 0) + chi3(y) * y * c
    return {l: v for l, v in out.items() if v}
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    for z in E['SER']:
        den = set(factorint(Fr(z).denominator))
        for p in E['admissible'](z, PMAX):
            pr = E['pred'](z, p); ph = {l: v for l, v in Phi(z, p).items() if l not in den}
            ratios = set(Fr(pr.get(l, 0)) / Fr(ph[l]) if ph.get(l) else (None if pr.get(l, 0) == 0 else 'inf') for l in set(pr) | set(ph))
            print(z, p, len(pr), len(ph), ratios)
