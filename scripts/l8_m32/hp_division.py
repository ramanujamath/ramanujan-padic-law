#!/usr/bin/env python3
"""Round 16 (obs:L8hpvals): divide F(n) = sqrt(n) V(n)/8 (high precision, l8_hp_avg.txt; F(n) = 0 for n = 0,1 mod 4) by
sum_k w(k) q^{k^2} for three weight patterns and try to identify each quotient coefficient c(m), m <= 42, by PSLQ at 1e-12
with u = log(1+sqrt2) and at most two L_p, p in {7,17,23,31,41,47,71,73,79}."""
import os, re, math, itertools
from mpmath import mp, mpf, sqrt, log, pslq
mp.dps = 20
u = log(1+sqrt(2))
def gen(p):
    for y in range(1, 400):
        for sg in (1, -1):
            x2 = sg*p + 2*y*y
            if x2 > 0 and math.isqrt(x2)**2 == x2: return math.isqrt(x2), y
def L(p):
    x, y = gen(p); return log((x+y*sqrt(2))/(x-y*sqrt(2)))
data = {n: mpf(0) for n in range(2, 44) if n % 4 in (0, 1)}
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_hp_avg.txt')):
    m = re.match(r'n = (\d+): sqrt\(n\) V\(n\)/8 = (-?[\d.]+)', line)
    if m: data[int(m.group(1))] = mpf(m.group(2))
def quot(pat, wt):
    s = lambda k: pat[(k-1) % 8] if k % 16 <= 8 and k % 16 != 0 else pat[(15 - (k % 16)) % 8]
    w = lambda k: (k if wt == 'k' else 1)*s(k)
    c = {}
    for n in range(2, 44):
        c[n-1] = data[n] - sum(w(k)*c.get(n-k*k, 0) for k in range(2, math.isqrt(n-1)+1))
    return c
for pat, wt in (((1, 0, 0, 0, -1, 0, 0, 0), 'k'), ((1, 0, 0, 0, 0, 0, -1, -1), '1'), ((1, -1, 1, 0, -1, 1, -1, 0), 'k')):
    c = quot(pat, wt); ok = 0; rows = []
    for m in sorted(c):
        v = c[m]
        if abs(v) < 1e-12: ok += 1; rows.append((m, 0)); continue
        found = None
        for k in range(0, 3):
            for sub in itertools.combinations([7, 17, 23, 31, 41, 47, 71, 73, 79], k):
                rel = pslq([v, u] + [L(p) for p in sub], tol=mpf(10)**-12, maxcoeff=300, maxsteps=10**5)
                if rel and rel[0]: found = (sub, rel); break
            if found: break
        ok += bool(found); rows.append((m, found))
    print(pat, wt, 'identified', ok, 'of', len(c)); print('   ', rows)
