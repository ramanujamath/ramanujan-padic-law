"""lem:L8archeichler and obs:L8archvalues (sec/digits.tex).

G_4(z,w) = -2 sum_{Gamma_0(4)/pm1} Q_1(cosh d(z, gamma w)) is evaluated to high precision by
    G_4(z,w) = Im(Phi'(z) + i Phi(z)/y)/(16 pi^3) - (4 pi/3) E_inf(w,2)/y     (Im z > height of w),
where Phi = sum_{n>=1} g_n n^{-3} q^n is the Eichler integral (D^{-3}) of
    g_w = theta^8 h (a + b h) / ((h - h(w))^2 (h + 16)),  h = eta(tau)^8/eta(4 tau)^8,
with a, b fixed by the principal part 4(tau-w)^{-2} - 8(w-wbar)^{-1}(tau-w)^{-1} of R_2 R_0 G_4(., w),
and E_inf(w,2) = sum_{Gamma_inf \ Gamma_0(4)/pm1} Im(gamma w)^2 (Chowla-Selberg / Fourier expansion).
Then the four values at P1, sigma P1, P2, sigma P2 of lem:L8archinput are identified by PSLQ.
Usage: python3 conjB_L8_archimedean_eichler.py [dps=130] [N=520]
"""
import sys, os, json
dps = sys.argv[1] if len(sys.argv) > 1 else '130'
Nt = sys.argv[2] if len(sys.argv) > 2 else '520'
sys.argv = ['lib', dps, Nt]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from conjB_L8_archimedean_eichler_lib import *
import math
from mpmath import pslq

def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b); return (g, y, x - (a // b) * y)

def red(z):
    """representative of Gamma_0(4) z of maximal imaginary part"""
    best = (z.imag, z)
    for c in range(4, 120, 4):
        for d in range(-300, 301):
            if math.gcd(c, d) != 1: continue
            v = z.imag / abs(c * z + d) ** 2
            if v > best[0] * (1 + mpf(10) ** -20):
                g, x, yv = egcd(d, c)
                best = (v, (x * z - yv) / (c * z + d))
    return best[1]

t3 = 1j * sqrt(mpf(3) / 2); te = 1j / sqrt(mpf(2))
W4 = lambda z: -1 / (4 * z); T12 = lambda z: z + mpf(1) / 2
# normalizer element applied to both points (G_4(gz1,gz2) = G_4(z1,z2)), chosen so that one point is high above the other
P = {'P1': (t3, te, lambda z: z), 'sigma P1': (-1 / (2 * t3), te / (2 * te + 1), lambda z: W4(T12(z))),
     'P2': (t3 / 2, te / 2, lambda z: z), 'sigma P2': (-1 / (4 * t3), (te + 1) / 2, W4)}
out = []
pr = lambda *a: (print(*a), out.append(' '.join(str(x) for x in a)))
pr('dps', mp.dps, 'terms', N, '  constant of the unfolded integral (should be 2 pi/3):', nstr(C0const() - 2 * pi / 3, 5))
vals = {}
for k, (a, b, g) in P.items():
    A = red(g(a)); B = red(g(b))
    U, w = (A, B) if A.imag > B.imag else (B, A)
    v, _, (hw, aa, bb) = G4(U, w)
    vals[k] = v.real
    pr(k, ' z =', nstr(U, 10), ' w =', nstr(w, 10), ' h(w) =', nstr(hw.real, 20))
    pr('   G_4 =', nstr(v.real, mp.dps - 5))
O1 = vals['P1'] + vals['sigma P1']; O2 = vals['P2'] + vals['sigma P2']
I = sqrt(3) / 2 * (O2 - O1)
pr('integral (sqrt3/2)(O(P2)-O(P1)) - log 2 =', nstr(I - log(2), 5))
r2, r3, r6 = sqrt(2), sqrt(3), sqrt(6); e = log(2 + r3); l2 = log(2); s = log(1 + r2)
L = [l2, log(3), e, s, log(5 + 2 * r6)]
names = [c + x for c in ('', 'r2*', 'r3*', 'r6*') for x in ('log2', 'log3', 'log(2+r3)', 'log(1+r2)', 'log(5+2r6)')]
mp.dps = int(dps) - 5
for k in vals:
    rel = pslq([vals[k]] + [c * x for c in (1, r2, r3, r6) for x in L], maxcoeff=10 ** 5, maxsteps=2 * 10 ** 5)
    pr('PSLQ', k, ':', rel[0], '* G_4 +', ' + '.join('%d*%s' % (c, n) for c, n in zip(rel[1:], names) if c), '= 0')
closed = {'P1': -(r3 / 6) * (l2 + 3 * e + 2 * s), 'sigma P1': -(r3 / 6) * (l2 + 3 * e - 2 * s),
          'P2': (r3 / 6) * (l2 - 3 * e - 2 * s), 'sigma P2': (r3 / 6) * (l2 - 3 * e + 2 * s)}
for k in vals:
    pr('closed form check', k, nstr(vals[k] - closed[k], 5))
pr('sqrt3*O(P1) + log(2 eps^3) =', nstr(r3 * O1 + l2 + 3 * e, 5), '   sqrt3*O(P2) - log(2/eps^3) =', nstr(r3 * O2 - l2 + 3 * e, 5))
here = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(here, '..', 'data', 'anomalous', 'outside', 'conjB_L8_archimedean_eichler.txt'), 'w').write('\n'.join(out) + '\n')
