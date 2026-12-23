#!/usr/bin/env python3
"""L8 at z = 1/800 (prop:L8m800, obs:L8m800): the four level-4 values v_g = G_4(g Q1), g in {1, sigma, rho, rho sigma},
Q1 = (t, tau_e), t = 2 tau_{-1/768} = 1 + 3 sqrt(-2)/2, tau_e = sqrt(-2)/2, with sigma Q1 = (-1/(2t), tau_e/(2tau_e+1)),
rho sigma Q1 ~ (t/2, tau_e/2), rho Q1 ~ (-1/(4t), (tau_e+1)/2) (the points of prop:L8m32red / obs:L8m32 for z0 = -1/768),
their character components A_1, A_3, A_2, A_6, and closed forms. Eichler-integral method of lem:L8archeichler.
Usage: python3 four_values_800.py [dps=125] [N=420] -> data/anomalous/families/motz/l8_800_four_values.txt"""
import sys, os, math
dps = sys.argv[1] if len(sys.argv) > 1 else '125'; Nt = sys.argv[2] if len(sys.argv) > 2 else '420'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['lib', dps, Nt]; sys.path.insert(0, os.path.join(HERE, '..'))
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
                g, x, yv = egcd(dd, c); best = (v, (x * z - yv) / (c * z + dd))
    return best[1]
def hts(w): return max((w.imag / abs(c * w + dd) ** 2 for c in range(4, 200, 4) for dd in range(-500, 501) if math.gcd(c, dd) == 1), default=0)
W4 = lambda z: -1 / (4 * z); T12 = lambda z: z + mpf(1) / 2
NORM = {'1': lambda z: z, 'W4': W4, 'W4T': lambda z: W4(T12(z)), 'TW4': lambda z: T12(W4(z)), 'T': T12}
def g4(a, b):
    best = None
    for gn, g in NORM.items():
        A = red(g(a)); B = red(g(b))
        for U, w in ((A, B), (B, A)):
            gap = U.imag - max(w.imag, hts(w))
            if best is None or gap > best[0]: best = (gap, U, w, gn)
    gap, U, w, gn = best; v, _, _ = G4(U, w); return v.real, float(gap)
te = 1j / sqrt(mpf(2)); t = 1 + 1j * sqrt(mpf(18)) / 2
pts = {'1': (t, te), 'sigma': (-1 / (2 * t), te / (2 * te + 1)), 'rho sigma': (t / 2, te / 2), 'rho': (-1 / (4 * t), (te + 1) / 2)}
out = [f'dps {dps}, N {Nt}']; v = {}
for k, (a, b) in pts.items():
    v[k], gap = g4(a, b); out.append(f'v_{k} = {nstr(v[k], int(dps) - 5)}   (gap {gap:.3f})')
s6 = sqrt(6)
A1 = v['1'] + v['sigma'] + v['rho'] + v['rho sigma']; A3 = v['1'] + v['sigma'] - v['rho'] - v['rho sigma']
A2 = v['1'] + v['rho'] - v['sigma'] - v['rho sigma']; A6 = v['1'] + v['rho sigma'] - v['sigma'] - v['rho']
chk = [('-(1/2)(v_1 - v_sigma) - G^eps(1/800) [closed form]', -(v['1'] - v['sigma']) / 2 - (log(5 + 2 * s6) - 2 * log((s6 + 1) / (s6 - 1))) / 3),
       ('A_1 - (6 log3 - 2 log2 - 8 log5)/3', A1 - (6 * log(3) - 2 * log(2) - 8 * log(5)) / 3),
       ('A_3 - (2 log2 - 2 log3)   [= -4 G^eps(tau_{-1/768},u_-)]', A3 - (2 * log(2) - 2 * log(3))),
       ('A_2', A2),
       ('A_6 + (4/3)(log(5+2s) - 2 log((s+1)/(s-1)))   [= -4 G^eps(tau_{1/800},u_-)]', A6 + mpf(4) / 3 * (log(5 + 2 * s6) - 2 * log((s6 + 1) / (s6 - 1)))),
       ('v_1 - (1/3) log(2(29-6s)/625)', v['1'] - log(2 * (29 - 6 * s6) / 625) / 3),
       ('v_sigma - (1/3) log(2(29+6s)/625)', v['sigma'] - log(2 * (29 + 6 * s6) / 625) / 3),
       ('v_rho_sigma - (1/3) log(27(29-6s)/2500)', v['rho sigma'] - log(27 * (29 - 6 * s6) / 2500) / 3),
       ('v_rho - (1/3) log(27(29+6s)/2500)', v['rho'] - log(27 * (29 + 6 * s6) / 2500) / 3)]
for nm, x in chk: out.append(f'{nm}: {nstr(x, 5)}')
txt = '\n'.join(out); print(txt)
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_800_four_values.txt'), 'w').write(txt + '\n')
