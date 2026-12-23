#!/usr/bin/env python3
"""Round 13 (rem:L8coef): test of the ideal-sum model c(m) = (1/2) sum_{N a = m} psi(a) log(alpha/alpha'), alpha totally positive,
log in [0, 4u), psi(p) = (sqrt2 / p) for split p, psi((q)) = (-2/q) for inert q, against sqrt(n) V(n)/8 = sum_k k s(k) c(n - k^2).
Prints the residual in units of u = log(1+sqrt2) for three choices of s(k)."""
import os, math, itertools
g = {'__file__': os.path.join(os.path.dirname(os.path.abspath(__file__)), 'local2_rule.py')}
exec(open(g['__file__']).read().split('for n in sorted(data):')[0], g)
data, fac, nstr = g['data'], g['fac'], g['nstr']
from mpmath import mp, mpf, sqrt, log, floor
from sympy import legendre_symbol
u = log(1+sqrt(2)); r2 = sqrt(2)
eps2 = (1+r2)**2
# ideals of Z[sqrt2] of norm m: enumerate totally positive elements a+b sqrt2 with N = m, modulo eps^2, log(alpha/alpha') in [0, 4u)
def tp_gens(m):
    out = []
    B = int(math.isqrt(m)) * 8 + 50
    for b in range(-B, B+1):
        a2 = m + 2*b*b
        a = math.isqrt(a2)
        if a*a == a2 and a > 0:
            al = a + b*r2; alc = a - b*r2
            if al > 0 and alc > 0:
                l = log(al/alc)
                if 0 <= l < 4*u - mpf(10)**-12: out.append((a, b, l))
    return out
def psi_elem(a, b, mode):
    # character on principal ideal (a+b sqrt2), via factorization of the norm
    m = a*a - 2*b*b; val = 1
    for p, e in fac(m).items():
        if p == 2: continue
        if p % 8 in (1, 7):
            # which prime above p divides alpha: sqrt2 = -a/b mod p (if p does not divide b)
            if b % p == 0: return None
            r = (-a*pow(b, -1, p)) % p
            ls = legendre_symbol(r, p)
            val *= ls**e if mode == 'qr' else 1
        else:
            if e % 2: return None
            q = p; t = legendre_symbol((-2) % q, q)
            val *= t**(e//2) if mode == 'qr' else 1
    return val
def c(m, mode):
    s = mpf(0)
    for a, b, l in tp_gens(m):
        ps = psi_elem(a, b, mode)
        if ps is None: continue
        s += ps*l/2
    return s
def sk(k, kind):
    if kind == 'r9':
        if k % 2: return {1:1,3:1,5:-1,7:-1}[k % 8]
        return -{1:1,3:-1}[(k//2) % 4] if k % 4 == 2 else 0
    if kind == 'm8odd': return {1:1,3:1,5:-1,7:-1}.get(k % 8, 0)
    if kind == 'all': return 1
for mode in ('qr',):
  for kind in ('r9', 'm8odd', 'all'):
    res = []
    for n in sorted(data):
        if n % 4 != 3: continue
        pred = sum(k*sk(k, kind)*c(n-k*k, mode) for k in range(1, math.isqrt(n-1)+1))
        res.append((n, float((data[n]/8 - pred)/u)))
    print(mode, kind, [(n, round(v, 3)) for n, v in res])
