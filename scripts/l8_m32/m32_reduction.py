#!/usr/bin/env python3
"""prop:L8m32red and obs:L8m32 (sec/families.tex): the L8 value at -1/32 on the CM cycle of thm:L8archlog2.

(1) Exact: the forms and matrices of the reduction
      G^eps(tau_{-1/32},u_-) = G_2(tau0,a) - G_2(tau0,b)                     (prop:L8involution; b = W'a mod 1)
                             = -(1/2)(G_4(tau3, taue) - G_4(tau3/2, (taue+1)/2))   (degeneracy maps X_0(8) -> X_0(4))
                             = -(1/2)(G_4(P1) - G_4(sigma P1))               (W_4 and (1 0; 4 1)),
    tau0 = sqrt(-6)/4, a = sqrt(-2)/4, b = 1/3 + sqrt(-2)/12, u_- = 1/2 + sqrt(-2)/4, tau3 = sqrt(-6)/2, taue = sqrt(-2)/2.
(2) h_4-values (Hauptmodul of X_0(4), 40 digits): X = (tau3/2,(taue+1)/2) ~ W_4^{-1} sigma P1, nu(rho P1) ~ sigma P2.
(3) The value from the 130-digit G_4 values of obs:L8archvalues, and the two genus components.
(4) Independent lattice-sum check of G_2(tau0,a) - G_2(tau0,b) on Gamma_0(8) (cut-off 3e4, ~1e-7).
Usage: python3 m32_reduction.py [T=3e4]"""
import os, sys, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
T = float(sys.argv[1]) if len(sys.argv) > 1 else 3e4
sys.argv = sys.argv[:1]
from fractions import Fraction as Fr
from exact_equiv import act, search
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

say('(1) exact steps')
# b = W'a mod 1: W'(tau) = -(4 tau + 3)/(8 tau + 4); a = root of [8,0,1]; W'a should be root of [24,32,11] = b - 1
Wp = (-4, -3, 8, 4)  # determinant -16+24 = 8 > 0, acts on H
say('   W\'a: form', act(Wp, (8, 0, 1)), '(b - 1 = -2/3 + sqrt(-2)/12 has form [24,32,11]); b: form [24,-16,3] = translate by 1:', act((1, 1, 0, 1), (24, 32, 11)))
# Gamma_0(4) = Gamma_0(8) u Gamma_0(8) r, r = (1 0; 4 1): r u_- = 2/11 + sqrt(-2)/44, form [88,-32,3]
say('   r u_-, r = (1 0;4 1): form', act((1, 0, 4, 1), (8, -8, 3)), ' (u_- = root of [8,-8,3])')
g8 = search((88, -32, 3), (24, -16, 3), N=8, R=60)
say('   gamma in Gamma_0(8) with gamma(r u_-) = b:', g8)
say('   delta_2 fibre over taue = sqrt(-2)/2: {taue/2, (taue+1)/2} = {a, u_-} (exact)')
# W_4 X = (-1/(2 tau3), -1/(2 taue + 2)); -1/(2 tau3) is the first coordinate of sigma P1; second: (1 0;4 1)
W4 = (0, -1, 4, 0)
say('   W_4 (taue+1)/2: form', act(W4, (8, -8, 3)), ' -> (1 0;4 1):', act((1, 0, 4, 1), act(W4, (8, -8, 3))), '= form of taue/(2taue+1) = [6,-4,1]')
say('   W_4 (tau3/2): form', act(W4, (8, 0, 3)), '= form of -1/(2 tau3) = sqrt(-6)/6 = [6,0,1]')

say('(2) h_4-identifications (40 digits)')
import h4_orbit as H
import rho_assign  # prints its own lines
from mpmath import mpf, sqrt as msqrt
X = (H.t3 / 2, (H.te + 1) / 2)
W4f = lambda z: -1 / (4 * z)
hv = (H.hval(W4f(X[0])), H.hval(W4f(X[1])))
say('   h4(W_4 X) - h4(sigma P1):', H.nstr(abs(hv[0] - H.ref['sigma P1'][0]) + abs(hv[1] - H.ref['sigma P1'][1]), 3))

say('(3) value from obs:L8archvalues (130 digits)')
from mpmath import mp, log, nstr
mp.dps = 130
vals = {}
for line in open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_archimedean_eichler.txt')):
    pass
lines = open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'outside', 'conjB_L8_archimedean_eichler.txt')).read().split('\n')
key = None
for ln in lines:
    for k in ('sigma P1', 'sigma P2', 'P1', 'P2'):
        if ln.startswith(k + ' '):
            key = k; break
    if ln.strip().startswith('G_4 =') and key:
        vals[key] = mp.mpf(ln.split('=')[1].strip()); key = None
r2, r3 = msqrt(2), msqrt(3)
w = log(1 + r2)
val = -(vals['P1'] - vals['sigma P1']) / 2
say('   -(1/2)(G_4(P1)-G_4(sigma P1)) =', nstr(val, 40))
say('   minus log(1+sqrt2)/sqrt3        =', nstr(val - w / r3, 5))
v1, vs, vr, vrs = vals['P1'], vals['sigma P1'], vals['sigma P2'], vals['P2']   # rho P1 ~ sigma P2, rho sigma P1 ~ P2
A2 = (v1 + vr) - (vs + vrs); A6 = (v1 + vrs) - (vs + vr); A3 = (v1 + vs) - (vr + vrs); A1 = v1 + vs + vr + vrs
say('   Q(sqrt2)-component A_2 =', nstr(A2, 5))
say('   Q(sqrt6)-component A_6 + (4/sqrt3) log(1+sqrt2) =', nstr(A6 + 4 * w / r3, 5))
say('   Q(sqrt3)-component (sqrt3/2) A_3 + log 2 =', nstr(r3 / 2 * A3 + log(2), 5), '  [the log 2 integral of thm:L8archlog2 is -(sqrt3/2) A_3]')
say('   trivial component sqrt3 A_1 + 6 log(2+sqrt3) =', nstr(r3 * A1 + 6 * log(2 + r3), 5))

say('(4) lattice sums on Gamma_0(8), cut-off', T)
sys.argv = sys.argv[:1]
spec = importlib.util.spec_from_file_location('gi', os.path.join(HERE, '..', 'l8_green_identification.py'))
GI = importlib.util.module_from_spec(spec); spec.loader.exec_module(GI)
mp.dps = 30
t0 = 1j * mp.sqrt(6) / 4; a = 1j * mp.sqrt(2) / 4; b = mp.mpf(1) / 3 + 1j * mp.sqrt(2) / 12
lat = GI.G2(t0, a, T) - GI.G2(t0, b, T)
say('   G_2(tau0,a) - G_2(tau0,b) = %.10f, -(1/2)(G_4(P1)-G_4(sigma P1)) = %.10f' % (float(lat), float(val)))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_m32_reduction.txt'), 'w').write('\n'.join(out) + '\n')
