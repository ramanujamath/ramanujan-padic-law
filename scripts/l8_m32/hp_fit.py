#!/usr/bin/env python3
"""Round 16 (obs:L8hpvals): PSLQ at 1e-14 for the high-precision averages of hp_avg.py (data l8_hp_avg.txt) against u = log(1+sqrt2) and L_p = log((x+y sqrt2)/(x-y sqrt2)), x^2-2y^2 = +-p, y minimal."""
import re, glob, math, itertools
from mpmath import mp, mpf, sqrt, log, pslq, nstr
mp.dps = 20
u = log(1+sqrt(2))
def gen(p):
    for y in range(1, 400):
        for sg in (1, -1):
            x2 = sg*p + 2*y*y
            if x2 > 0 and math.isqrt(x2)**2 == x2: return math.isqrt(x2), y
def L(p):
    x, y = gen(p); return log((x+y*sqrt(2))/(x-y*sqrt(2)))
primes = [p for p in range(3, 300) if all(p % q for q in range(2, p)) and p % 8 in (1, 7)]
F = {}
import os
for f in [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_hp_avg.txt')]:
    for line in open(f):
        m = re.match(r'n = (\d+): sqrt\(n\) V\(n\)/8 = (-?[\d.]+)', line)
        if m: F[int(m.group(1))] = mpf(m.group(2))
for n in sorted(F):
    v = F[n]; cands = sorted({p for k in range(0, 2*math.isqrt(4*n)+2) for N in (n-k*k, 2*n-k*k, 4*n-k*k) if N > 0 for p in primes if N % p == 0})
    best = None
    for k in range(0, 4):
        for sub in itertools.combinations(cands, k):
            rel = pslq([v, u] + [L(p) for p in sub], tol=mpf(10)**-14, maxcoeff=2000, maxsteps=10**5)
            if rel and rel[0]:
                if best is None or max(map(abs, rel)) < max(map(abs, best[1])): best = (sub, rel)
        if best: break
    print(n, nstr(v, 16), best)
