#!/usr/bin/env python3
"""Round 15 (obs:L8hp): high-precision twisted averages through the closed form of thm:L8green.
Uses G_2(tau, Z_{-4}) = -2 sqrt2 (V(tau + 1/2) - V(tau)) (checked against lattice sums to 1e-8 at three points), so
sqrt(n) V(n)/8 = -(sqrt(n) sqrt2/4) sum_{z in Heeg_8(-32n)} chi_{-8}(z) (V(z + 1/2) - V(z)).
Usage: python3 hp_avg.py n1 n2 ...  (DPS=... sets the precision, default 30)"""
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
def Vsafe(tau):
    # the vertical path of LG.V must avoid the poles (e.g. Re tau = 1/2 passes u_-); evaluate V at tau, at W_8 tau
    # (V(W_8 tau) = -V(tau)) and at gamma tau for gamma = (1 0; 8 1) in Gamma_0(8), and take two values that agree
    cands = [LG.V(tau, p0), -LG.V(-1/(8*tau), p0), LG.V(tau/(8*tau + 1), p0)]
    tol = mp.mpf(10)**(-mp.mp.dps + 8)
    for i in range(3):
        for j in range(i+1, 3):
            if abs(cands[i] - cands[j]) < tol*max(1, abs(cands[i])): return cands[i]
    raise ValueError('no two evaluations agree at %s: %s' % (tau, cands))
for n in map(int, sys.argv[1:]):
    s = mp.mpf(0)
    for Q in e['heegner'](-32*n):
        A, B, C = Q
        z = mp.mpc(-mp.mpf(B)/(2*A), mp.sqrt(32*n)/(2*A))
        s += e['chi'](Q, -8)*(Vsafe(z + mp.mpf(1)/2) - Vsafe(z))
    val = -mp.sqrt(n)*mp.sqrt(2)/4*s
    print('n = %d: sqrt(n) V(n)/8 = %s  (/u = %s)' % (n, mp.nstr(val, mp.mp.dps-5), mp.nstr(val/u, mp.mp.dps-5)), flush=True)
