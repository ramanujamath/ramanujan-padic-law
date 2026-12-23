#!/usr/bin/env python3
"""Round 12 (rem:L8swap): try to read universal coefficients a(m), m = 2 mod 4, off the unit coefficients U(n), n = 3 mod 4,
assuming the k = 2 mod 4 terms carry no unit (the closure that rem:L8swap rules out: the a(m) grow exponentially).
Weights k s(k) as in obs:L8localtwo."""
import sys, os, math
g = {'__file__': os.path.expanduser('~/ramanujan-padic-law/scripts/l8_m32/local2_rule.py')}
exec(open(g['__file__']).read().split('for n in sorted(data):')[0], g)
data, terms, Lstar, u, fac, nstr = g['data'], g['terms'], g['Lstar'], g['u'], g['fac'], g['nstr']
def s(k):
    if k % 2: return {1:1,3:1,5:-1,7:-1}[k % 8]
    return -{1:1,3:-1}[(k//2) % 4] if k % 4 == 2 else 0
U = {n: (data[n]/8 - sum(k*c*Lstar(p) for k, m, p, c in terms(n)))/u for n in data if n % 4 == 3}
a = {}
for n in sorted(U):
    if n - 1 in a: continue
    rest = U[n] - sum(k*s(k)*a.get(n-k*k, 0) for k in range(3, math.isqrt(n-1)+1, 2))
    a[n-1] = rest
def desc(m):
    F = fac(m); return '*'.join('%d^%d' % (p, e) if e > 1 else str(p) for p, e in sorted(F.items()))
for m in sorted(a):
    F = fac(m)
    inert_odd = [p for p, e in F.items() if p % 8 in (3, 5) and e % 2]
    print('m=%3d (%s) a=%s  inert-odd=%s' % (m, desc(m), nstr(a[m], 5), inert_odd))
