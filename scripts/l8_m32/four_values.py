#!/usr/bin/env python3
"""The four level-4 values G_4(P1), G_4(sigma P1), G_4(P2), G_4(sigma P2) of lem:L8archinput, with tau3 replaced by
t = sqrt(-d)/2, where tau_{z0} = sqrt(-d)/4 is the CM point of a rational L8 series z0 (d = 6: 1/64, d = 22: 1/1600).
Same Eichler-integral method as scripts/conjB_L8_archimedean_eichler.py (lem:L8archeichler).
Usage: python3 four_values.py d [dps=100] [N=420]"""
import sys, os, math
d = int(sys.argv[1]); dps = sys.argv[2] if len(sys.argv) > 2 else '100'; Nt = sys.argv[3] if len(sys.argv) > 3 else '420'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['lib', dps, Nt]
sys.path.insert(0, os.path.join(HERE, '..'))
from conjB_L8_archimedean_eichler_lib import *
def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b); return (g, y, x - (a // b) * y)
def red(z):
    best = (z.imag, z)
    for c in range(4, 160, 4):
        for dd in range(-400, 401):
            if math.gcd(c, dd) != 1: continue
            v = z.imag / abs(c * z + dd) ** 2
            if v > best[0] * (1 + mpf(10) ** -20):
                g, x, yv = egcd(dd, c)
                best = (v, (x * z - yv) / (c * z + dd))
    return best[1]
t = 1j * sqrt(mpf(d)) / 2; te = 1j / sqrt(mpf(2))
W4 = lambda z: -1 / (4 * z); T12 = lambda z: z + mpf(1) / 2
P = {'P1': (t, te), 'sigma P1': (-1 / (2 * t), te / (2 * te + 1)), 'P2': (t / 2, te / 2), 'sigma P2': (-1 / (4 * t), (te + 1) / 2)}
# try the normalizer elements 1, W4, W4 T12, T12 W4, T12 on both points; keep the best gap Im(U) - height(w)
G = {'1': lambda z: z, 'W4': W4, 'W4T': lambda z: W4(T12(z)), 'TW4': lambda z: T12(W4(z)), 'T': T12}
def hts(w):
    return max((w.imag / abs(c * w + dd) ** 2 for c in range(4, 200, 4) for dd in range(-500, 501) if math.gcd(c, dd) == 1), default=0)
vals = {}
for k, (a, b) in P.items():
    best = None
    for gn, g in G.items():
        A = red(g(a)); B = red(g(b))
        for U, w in ((A, B), (B, A)):
            gap = U.imag - max(w.imag, hts(w))
            if best is None or gap > best[0]: best = (gap, U, w, gn)
    gap, U, w, gn = best
    v, _, _ = G4(U, w)
    vals[k] = v.real
    print(k, 'via', gn, 'gap %.3f' % float(gap), 'G_4 =', nstr(v.real, int(dps) - 5), flush=True)
import json
json.dump({k: str(v) for k, v in vals.items()}, open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_four_values_d%d.json' % d), 'w'), indent=1)
