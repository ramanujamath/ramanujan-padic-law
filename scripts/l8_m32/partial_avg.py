#!/usr/bin/env python3
"""prop:L8partial (sec/families.tex): the quadratic L8 value as a genus-twisted partial average.
On X_0(8) the CM points of discriminant -32 are a = [8,0,1], b = [24,-16,3], u_+ = [24,8,1], u_- = [8,-8,3];
the genus character chi_8 (= chi_{-4}) of -32 = 8 * (-4) is +1, -1, +1, -1 on them (values represented: 1; 3, 11, 43; 1, 33; 3, 19).
Z_8 = a - b + u_+ - u_-.  Exact: G^eps(tau_{z'},u_-) = G_2(tau_{z0}, Z_8) + G^eps(tau_{z0},u_-).
Lattice sums on Gamma_0(8) (cut-off T) for z0 = 1/64, 1/1600, and the identification of G^eps(tau_{z0},u_-)."""
import os, sys, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
T = float(sys.argv[1]) if len(sys.argv) > 1 else 3e4
sys.argv = sys.argv[:1]
from mpmath import mp, mpf, sqrt, log, nstr
spec = importlib.util.spec_from_file_location('gi', os.path.join(HERE, '..', 'l8_green_identification.py'))
GI = importlib.util.module_from_spec(spec); spec.loader.exec_module(GI)
mp.dps = 30
out = []
def say(*x):
    s = ' '.join(str(y) for y in x); print(s); out.append(s)
def chi(Q):
    A, B, C = Q
    for x in range(-5, 6):
        for y in range(-5, 6):
            n = A*x*x + B*x*y + C*y*y
            if n % 2: return 1 if n % 8 in (1, 7) else -1
say('chi_8 on a, b, u_+, u_-:', [chi(Q) for Q in [(8, 0, 1), (24, -16, 3), (24, 8, 1), (8, -8, 3)]])
r2 = sqrt(2)
pts = {'a': 1j*r2/4, 'b': mpf(1)/3 + 1j*r2/12, 'u+': -mpf(1)/6 + 1j*r2/12, 'u-': mpf(1)/2 + 1j*r2/4}
for d, name, Wexp, val in ((6, '1/64', log(2), log(1+r2)/sqrt(3)), (22, '1/1600', log(mpf(25)/8), (2*log(9+4*r2) - log(49) - log(1+r2))/sqrt(11))):
    t0 = 1j*sqrt(d)/4
    g = {k: GI.G2(t0, p, T) for k, p in pts.items()}
    Z8 = g['a'] - g['b'] + g['u+'] - g['u-']
    Geps0 = g['u-'] - g['u+']
    say('z0 = %s: G_2(tau,Z_8) = %.9f, G^eps(tau_z0,u_-) = %.9f, log(W^-1)/(2 sqrt(d/2)) = %.9f' % (name, float(Z8), float(Geps0), float(Wexp/(2*sqrt(mpf(d)/2)))))
    say('    G_2(tau,Z_8) + G^eps(tau_z0,u_-) = %.9f, quadratic value (obs) = %.9f, predicted G_2(tau,Z_8) = %.9f' % (float(Z8 + Geps0), float(val), float(val - Wexp/(2*sqrt(mpf(d)/2)))))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_partial_avg.txt'), 'w').write('\n'.join(out) + '\n')
