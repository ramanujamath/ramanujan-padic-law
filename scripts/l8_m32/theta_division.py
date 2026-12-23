#!/usr/bin/env python3
"""Round 15 (rem:L8hp): divide F(n) = sqrt(n) V(n)/8 (n <= 43, zero for n = 0,1 mod 4) by the unary theta series
sum_k w(k) q^{k^2}, w(k) = k s(k) or s(k), s a sign pattern modulo 16 (s(1) = 1); prints the patterns with the smallest quotient coefficients."""
import re, glob, math, os
from mpmath import mp, mpf, sqrt, log
mp.dps = 20
D0 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz')
data = {}
for f in ('l8_eis_values_T40000.txt', 'l8_eis_values_hi.txt', 'l8_eis_values_r9.txt'):
    for line in open(os.path.join(D0, f)):
        m = re.match(r'n = (\d+): .*sqrt\(n\) V = (-?[\d.]+);', line)
        if m: data[int(m.group(1))] = mpf(m.group(2))/8
u = log(1+sqrt(2))
import itertools, numpy as np
D = {n: float(data[n]/u) for n in data if n <= 43}
for n in range(2, 44): D.setdefault(n, 0.0)
best = []
for pat in itertools.product((-1, 0, 1), repeat=8):
    if pat[0] != 1: continue
    for wt in ('k', '1'):
        s = lambda k: pat[(k-1) % 8] if k % 16 <= 8 and k % 16 != 0 else pat[(15 - (k % 16)) % 8]
        w = lambda k: (k if wt == 'k' else 1)*s(k)
        c = {}; ok = True
        for n in range(2, 44):
            c[n-1] = D[n] - sum(w(k)*c.get(n-k*k, 0.0) for k in range(2, math.isqrt(n-1)+1))
        mx = max(abs(v) for v in c.values())
        frac = sum(abs(v - round(v)) for m, v in c.items() if m % 4 in (2,))  # unit-only where expected?
        best.append((mx, pat, wt))
best.sort(); [print(b) for b in best[:12]]
