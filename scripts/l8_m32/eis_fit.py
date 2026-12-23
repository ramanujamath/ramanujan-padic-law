#!/usr/bin/env python3
"""Round 7 (obs:L8eisfit): integer relations between sqrt(n) V(n) (eis_test.py), log(1+sqrt2) and log|pi/pibar| for split primes p of Q(sqrt2)."""
import re, math, itertools
from mpmath import mp, mpf, sqrt, log, pslq, nstr
mp.dps = 20
u = log(1+sqrt(2))
def gen(p):
    for y in range(1, 200):
        for s in (1, -1):
            x2 = p*s + 2*y*y
            if x2 > 0 and int(math.isqrt(x2))**2 == x2: return (math.isqrt(x2), y)
def L(p):
    x, y = gen(p); return log(abs((x+y*sqrt(2))/(x-y*sqrt(2))))
data = {}
import os
D0 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz')
for f in [os.path.join(D0, 'l8_eis_values_T40000.txt'), os.path.join(D0, 'l8_eis_values_hi.txt')]:
    for line in open(f):
        m = re.match(r'n = (\d+): .*sqrt\(n\) V = (-?[\d.]+);', line)
        if m: data[int(m.group(1))] = (mpf(m.group(2)), f)
primes = [p for p in range(3, 400) if all(p % q for q in range(2, p)) and p % 8 in (1, 7)]
for n in sorted(data):
    v, f = data[n]
    if abs(v) < 1e-2: continue
    tol = mpf(10)**(-5 if 'T40000' in f else -6)
    # candidate primes: split p dividing n - k^2 (n odd) or 2n - k^2 (n even)
    cands = sorted({p for k in range(1, 2*math.isqrt(2*n)+2) for N in (n-k*k, 2*n-k*k, 4*n-k*k) if N > 0 for p in primes if N % p == 0})
    best = None
    for k in range(0, 3):
        for sub in itertools.combinations(cands, k):
            rel = pslq([v, u] + [L(p) for p in sub], tol=tol, maxcoeff=200, maxsteps=10**5)
            if rel and abs(rel[0]) == 1:
                rel = [r*rel[0] for r in rel]
                if best is None or max(map(abs, rel)) < max(map(abs, best[1])): best = (sub, rel)
        if best: break
    print('n=%2d (n mod 8 = %d) sqrt(n)V = %s :' % (n, n % 8, nstr(v, 12)), best, ' gens', {p: gen(p) for p in (best[0] if best else [])})
