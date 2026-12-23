#!/usr/bin/env python3
"""prop:L8gkz (round 6): the doubly genus-twisted average.
For z0 = 1/64 (D = -96) and 1/1600 (D = -352): the eight Gamma_0(8)-classes of Heegner forms [8a', b, c] of discriminant D
(distinct h_8-values; larger forms found by search all repeat these values), the genus character chi_{-8} on them,
the action of S, W_8, iota on a, b, u_+, u_- (h_8-values), and the lattice sums of G_2(tau', Z_{-4})
(cut-off T, ~1e-5 at the lowest points). Checks sum chi_{-8}(tau') G_2(tau', Z_{-4}) = 8 G^eps(tau_{z'}, u_-)."""
import os, sys, importlib.util, math
HERE = os.path.dirname(os.path.abspath(__file__))
T = float(sys.argv[1]) if len(sys.argv) > 1 else 3e4
sys.argv = sys.argv[:1]
from mpmath import mp, mpf, sqrt, log, nstr
from cypari2 import Pari
pari = Pari(); pari('default(realprecision, 40)')
pari('h8(t) = eta(4*t,1)^12/(eta(2*t,1)^4*eta(8*t,1)^8)')
spec = importlib.util.spec_from_file_location('gi', os.path.join(HERE, '..', 'l8_green_identification.py'))
GI = importlib.util.module_from_spec(spec); spec.loader.exec_module(GI)
mp.dps = 30
out = []
def say(*x):
    s = ' '.join(str(y) for y in x); print(s); out.append(s)
def chi_m8(Q):
    A, B, C = Q
    for x in range(-6, 7):
        for y in range(-6, 7):
            n = A*x*x + B*x*y + C*y*y
            if n > 0 and n % 2:
                return 1 if n % 8 in (1, 3) else -1
say('action on the disc -32 points (h_8): iota = (4t+1)/(8t+4) swaps a, b and fixes u_+-; W_8 fixes a, b and swaps u_+-; S^{-1} sends a, b, u_+, u_- to u_-, u_+, b, a')
for k, v in (('a', 'I*sqrt(2)/4'), ('b', '1/3+I*sqrt(2)/12'), ('u+', '-1/6+I*sqrt(2)/12'), ('u-', '1/2+I*sqrt(2)/4')):
    say('   h8(%s) = %s, h8(iota %s) = %s, h8(%s - 1/2) = %s' % (k, pari('real(h8(%s))' % v), k, pari('real(h8((4*(%s)+1)/(8*(%s)+4)))' % (v, v)), k, pari('real(h8(%s-1/2))' % v)))
r2 = sqrt(2)
Zpts = [(1, 1j*r2/4), (-1, mpf(1)/3 + 1j*r2/12), (1, -mpf(1)/6 + 1j*r2/12), (-1, mpf(1)/2 + 1j*r2/4)]
classes = {-96: [(8, 0, 3), (8, 8, 5), (24, 0, 1), (24, 24, 7), (40, -32, 7), (40, -8, 1), (56, -32, 5), (56, -24, 3)],
           -352: [(8, 0, 11), (8, 8, 13), (88, 0, 1), (88, 88, 23), (104, -96, 23), (104, -8, 1), (184, -96, 13), (184, -88, 11)]}
target = {-96: log(1+r2)/sqrt(3), -352: (2*log(9+4*r2) - log(49) - log(1+r2))/sqrt(11)}
for D, reps in classes.items():
    say('D = %d:' % D)
    hv = []
    tot = mpf(0)
    for Q in reps:
        A, B, C = Q
        tp = (-B + 1j*sqrt(-D))/(2*A)
        h = complex(pari('h8((-(%d)+sqrt(%d))/(2*%d))' % (B, D, A)))
        hv.append(h)
        v = sum(s*GI.G2(tp, p, T) for s, p in Zpts)
        c = chi_m8(Q); tot += c*v
        say('   form %-14s h_8 = %-22s chi_-8 = %+d   G_2(tau,Z_-4) = %.9f' % (Q, '%.12g' % h.real, c, float(v)))
    say('   distinct h_8-values: %s' % (len(set(round(x.real, 12) for x in hv)) == 8))
    say('   sum chi_-8 G_2(tau,Z_-4) = %.8f, 8 * quadratic value = %.8f' % (float(tot), float(8*target[D])))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_orbit_avg.txt'), 'w').write('\n'.join(out) + '\n')
