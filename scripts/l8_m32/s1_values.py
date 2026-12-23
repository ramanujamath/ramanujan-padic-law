#!/usr/bin/env python3
"""Round 14 (obs:L8s1): weight-0 twisted averages
C(m) = sum_{z in Heeg_8(-32m)} chi_{-8}(z) sum_{w in {a,b,u+,u-}} chi_{-4}(w) log|t(z) - t(w)|,
t = eta(4tau)^12 / (eta(2tau)^4 eta(8tau)^8), a Hauptmodul of X_0(8) (simple pole at infinity).
Usage: python3 s1_values.py m1 m2 ...  (DPS=... sets the precision)"""
import sys, os, math
from mpmath import mp, mpf, mpc, exp, pi, qp, log, sqrt, nstr
mp.dps = int(os.environ.get("DPS", 40))
HERE = os.path.dirname(os.path.abspath(__file__))
e = {'__file__': os.path.join(HERE, 'eis_test.py')}
exec(open(os.path.join(HERE, 'eis_test.py')).read().split('r2 = 2**0.5')[0].replace("args = [a for a", "args = []; _ = [a for a"), e)
def eta(tau):
    return exp(2j*pi*tau/24)*qp(exp(2j*pi*tau))
def t(tau):
    return eta(4*tau)**12/(eta(2*tau)**4*eta(8*tau)**8)
r2 = sqrt(2)
W = [((8, 0, 1), mpc(0, r2/4)), ((24, -16, 3), mpc(mpf(1)/3, r2/12)), ((24, 8, 1), mpc(-mpf(1)/6, r2/12)), ((8, -8, 3), mpc(mpf(1)/2, r2/4))]
Wt = [(e['chi'](Q, -4), t(w)) for Q, w in W]
u = log(1+r2)
for m in map(int, sys.argv[1:]):
    D = -32*m; H = e['heegner'](D); s = mpf(0)
    for Q in H:
        A, B, C = Q; z = mpc(-mpf(B)/(2*A), sqrt(-D)/(2*A))
        tz = t(z)
        s += e['chi'](Q, -8)*sum(sg*log(abs(tz - tw)) for sg, tw in Wt)
    print('m = %d: %d points, C(m) = %s, C(m)/u = %s' % (m, len(H), nstr(s, 25), nstr(s/u, 15)), flush=True)
