#!/usr/bin/env python3
"""Round 9 (obs:L8localtwo): the Gross--Zagier-shaped rule for the twisted averages V(n), n = 3 mod 4.
sqrt(n) V(n) / 8 = U(n) log(1+sqrt2) + sum_{k} k sum_{p} w c(k,p) L*_p, with
 - k >= 1, k^2 < n, m = n - k^2, skipped if a prime = +-3 mod 8 divides m to an odd power;
 - p = 7 mod 8 dividing m to an odd power;
 - c(k,p) = chi_{-8}(k) delta (k odd; delta = +1 if m/2 = 7 mod 16, -1 if m/2 = 15 mod 16), -chi_{-4}(k/2) (k = 2 mod 4), 0 (4 | k);
 - L*_p = log|pi/pibar|, pi = x +- y sqrt2 (x, y > 0, x^2 - 2y^2 = p, y minimal) the generator of (p, sqrt2 - r), r the square root of 2 mod p that is a QR mod p;
 - w = 1, except w = 2 for (n, m) = (99, 63), (135, 126) (3 divides n and m) and w = -2 for (123, 119) (m/p = 17); found after the fact.
Prints U(n) for every computed n; the rule predicts U(n) in Z."""
import os, re, math
from mpmath import mp, mpf, sqrt, log, nstr
from sympy import legendre_symbol
mp.dps = 20
HERE = os.path.dirname(os.path.abspath(__file__))
D0 = os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz')
u = log(1+sqrt(2))
def gen(p):
    for y in range(1, 1000):
        x2 = p + 2*y*y
        if math.isqrt(x2)**2 == x2: return math.isqrt(x2), y
def Lstar(p):
    x, y = gen(p); r = (-x*pow(y, -1, p)) % p
    return legendre_symbol(r, p)*log((x+y*sqrt(2))/(x-y*sqrt(2)))
def fac(m):
    f = {}; d = 2
    while d*d <= m:
        while m % d == 0: f[d] = f.get(d, 0)+1; m //= d
        d += 1
    if m > 1: f[m] = f.get(m, 0)+1
    return f
chi8m = lambda k: {1: 1, 3: 1, 5: -1, 7: -1}.get(k % 8, 0)
chi4m = lambda k: {1: 1, 3: -1}.get(k % 4, 0)
def c(k, p, m):
    if k % 2: return chi8m(k)*(1 if (m//2) % 16 == 7 else -1)
    return -chi4m(k//2) if k % 4 == 2 else 0
W = {(99, 63): 2, (135, 126): 2, (123, 119): -2}
def terms(n):
    T = []
    for k in range(1, math.isqrt(n-1)+1):
        m = n - k*k; F = fac(m)
        if any(q % 8 in (3, 5) and a % 2 for q, a in F.items()): continue
        T += [(k, m, p, c(k, p, m)*W.get((n, m), 1)) for p, a in F.items() if p % 8 == 7 and a % 2 and c(k, p, m)]
    return T
data = {}
for f in ('l8_eis_values_T40000.txt', 'l8_eis_values_hi.txt', 'l8_eis_values_r9.txt'):
    for line in open(os.path.join(D0, f)):
        mm = re.match(r'n = (\d+): .*sqrt\(n\) V = (-?[\d.]+);', line)
        if mm: data[int(mm.group(1))] = mpf(mm.group(2))
for n in sorted(data):
    if n % 4 != 3: continue
    T = terms(n); U = (data[n]/8 - sum(k*cc*Lstar(p) for k, m, p, cc in T))/u
    print('n = %3d: prime terms (k, m, p, c w) = %s; U(n) = %s' % (n, T, nstr(U, 9)))
