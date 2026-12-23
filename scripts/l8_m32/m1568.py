#!/usr/bin/env python3
"""obs:L8m1568 (sec/families.tex): the L8 value at -1/1568, through the pairing 1/1600 <-> -1/1568 (prop:L8involution)
and the reduction of prop:L8m32red(a). Uses data/anomalous/families/motz/l8_four_values_d22.json (run four_values.py 22 125 440 first).
Checks: x(sqrt(-22)/4) = 1/1600; the four character components; the value
   G^eps(tau_{-1/1568},u_-) = -(1/2)(G_4(P1)-G_4(sigma P1)) = (1/sqrt11) log((9+4 sqrt2)^2/(49 (1+sqrt2)));
and a lattice sum on Gamma_0(8) of G^eps(tau_{-1/1568},u_-) directly (cut-off T, ~1e-7)."""
import os, sys, json, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
T = float(sys.argv[1]) if len(sys.argv) > 1 else 3e4
sys.argv = sys.argv[:1]
from mpmath import mp, mpf, mpc, sqrt, log, pslq, nstr
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
mp.dps = 40
def eta(t):
    t = mpc(t); fac = mpc(1)
    for _ in range(200):
        n = int(mp.nint(t.real))
        if n: fac *= mp.exp(mp.pi*1j*n/12); t -= n
        if abs(t) < 1-1e-12: fac /= mp.sqrt(-1j*t); t = -1/t
        else: break
    return fac*mp.exp(2j*mp.pi*t/24)*mp.qp(mp.exp(2j*mp.pi*t))
tf = lambda u: eta(u)**4*eta(2*u)**-10*eta(4*u)**2*eta(8*u)**4
xf = lambda u: (lambda t: t*(1-12*t+32*t**2)/(1-32*t**2)**2)(tf(u))
t0 = 1j*sqrt(mpf(22))/4
say('x(sqrt(-22)/4) - 1/1600 =', nstr(abs(xf(t0) - mpf(1)/1600), 3), '  x(sqrt(-22)/4 + 1/2) + 1/1568 =', nstr(abs(xf(t0 + mpf(1)/2) + mpf(1)/1568), 3))
mp.dps = 120
v = {k: mpf(s) for k, s in json.load(open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_four_values_d22.json'))).items()}
v1, vs, vr, vrs = v['P1'], v['sigma P1'], v['sigma P2'], v['P2']    # rho P1 ~ sigma P2 as for 1/64 (h_4 values in h4_d22.py)
r2, r11 = sqrt(2), sqrt(11)
A1 = v1+vs+vr+vrs; A11 = v1+vs-vr-vrs; A2 = v1+vr-vs-vrs; A22 = v1+vrs-vs-vr
L = [log(p) for p in (2, 3, 5, 7, 11)] + [log(1+r2), log(10+3*r11), log(197+42*sqrt(22))]
say('Q(sqrt11)-component: sqrt11*A11 =', nstr(r11*A11, 30), '  PSLQ vs log 2,3,5,7,11,units:', pslq([r11*A11]+L, maxcoeff=10**5, maxsteps=10**6))
say('   -(sqrt11/2)*A11 - log(25/8) =', nstr(-r11/2*A11 - log(mpf(25)/8), 5), '  [log W_{1/1600} = log(8/25), ord_2 = 3]')
say('Q(sqrt2)-component A2 =', nstr(A2, 5))
val = -(v1 - vs)/2
closed = (2*log(9+4*r2) - log(49) - log(1+r2))/r11
say('value -(1/2)(G_4(P1)-G_4(sigma P1)) =', nstr(val, 40))
say('   minus (1/sqrt11) log((9+4sqrt2)^2/(49(1+sqrt2))) =', nstr(val - closed, 5))
say('   PSLQ [sqrt11*value, log(1+sqrt2), log((2sqrt2+1)/(2sqrt2-1))]:', pslq([r11*val, log(1+r2), log((2*r2+1)/(2*r2-1))], maxcoeff=10**4, maxsteps=10**6))
say('Q(sqrt22)-component A22 + 4*value =', nstr(A22 + 4*val, 5))
say('trivial component A1 =', nstr(A1, 30), ' PSLQ sqrt11*A1:', pslq([r11*A1]+L, maxcoeff=10**5, maxsteps=10**6))
spec = importlib.util.spec_from_file_location('gi', os.path.join(HERE, '..', 'l8_green_identification.py'))
GI = importlib.util.module_from_spec(spec); spec.loader.exec_module(GI)
mp.dps = 30
um = mpf(1)/2 + 1j*sqrt(2)/4; up = -mpf(1)/6 + 1j*sqrt(2)/12
tz = t0 + mpf(1)/2
lat = GI.G2(tz, um, T) - GI.G2(tz, up, T)
say('lattice sum G^eps(tau_{-1/1568},u_-) = %.10f (cut-off %g), value = %.10f' % (float(lat), T, float(val)))
open(os.path.join(HERE, '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_m1568.txt'), 'w').write('\n'.join(out) + '\n')
