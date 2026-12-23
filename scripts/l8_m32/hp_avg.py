#!/usr/bin/env python3
"""Round 15 (obs:L8hp): high-precision twisted averages through the closed form of thm:L8green.
Uses G_2(tau, Z_{-4}) = -2 sqrt2 (V(tau + 1/2) - V(tau)) (checked against lattice sums to 1e-8 at three points), so
sqrt(n) V(n)/8 = -(sqrt(n) sqrt2/4) sum_{z in Heeg_8(-32n)} chi_{-8}(z) (V(z + 1/2) - V(z)).
Usage: python3 hp_avg.py n1 n2 ...  (DPS=... sets the precision, default 30); each point is evaluated by one path integral that stays away from the poles"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import mpmath as mp
import l8_green_identification as LG
mp.mp.dps = int(os.environ.get('DPS', 30))
e = {'__file__': os.path.join(HERE, 'eis_test.py')}
exec(open(os.path.join(HERE, 'eis_test.py')).read().split('r2 = 2**0.5')[0].replace("args = [a for a", "args = []; _ = [a for a"), e)
p0 = mp.catalan/2
u = mp.log(1+mp.sqrt(2))
# real parts (mod 1) and heights of the Gamma_0(8)-images of the poles u_- and u_+ with Im > 0.02
import math
def _poles():
    out = []
    for w in (mp.mpc(mp.mpf(1)/2, mp.sqrt(2)/4), mp.mpc(-mp.mpf(1)/6, mp.sqrt(2)/12)):
        for c8 in range(0, 12):
            c = 8*c8
            for d in range(-60, 61):
                if math.gcd(c, d) != 1 or (c == 0 and d != 1): continue
                a = pow(d, -1, c) if c > 1 else 1; b = (a*d - 1)//c if c else 0
                if c == 0: a, b = 1, 0
                z = (a*w + b)/(c*w + d)
                if mp.im(z) > 0.02: out.append((float(mp.re(z)) % 1.0, float(mp.im(z))))
    return out
POLES = _poles()
def _clear(tau):
    x = float(mp.re(tau)) % 1.0; y = float(mp.im(tau))
    return all(not (abs(((x - px + 0.5) % 1.0) - 0.5) < 0.02 and py > y - 0.02) for px, py in POLES)
def Vsafe(tau):
    # one path integral, at tau or at an image under W_8 (V(W_8 tau) = -V(tau)) or gamma = (1 0; 8 1), whose vertical path stays away from the poles
    for f, sg in ((lambda t: t, 1), (lambda t: -1/(8*t), -1), (lambda t: t/(8*t + 1), 1), (lambda t: -1/(8*t/(8*t + 1)), -1)):
        t2 = f(tau)
        if _clear(t2): return sg*LG.V(t2, p0)
    raise ValueError('no clear path at %s' % tau)
for n in map(int, sys.argv[1:]):
    s = mp.mpf(0)
    for Q in e['heegner'](-32*n):
        A, B, C = Q
        z = mp.mpc(-mp.mpf(B)/(2*A), mp.sqrt(32*n)/(2*A))
        s += e['chi'](Q, -8)*(Vsafe(z + mp.mpf(1)/2) - Vsafe(z))
    val = -mp.sqrt(n)*mp.sqrt(2)/4*s
    print('n = %d: sqrt(n) V(n)/8 = %s  (/u = %s)' % (n, mp.nstr(val, mp.mp.dps-3), mp.nstr(val/u, mp.mp.dps-3)), flush=True)
