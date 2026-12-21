#!/usr/bin/env python3
"""Checks for prop:L8involution (sec/families.tex): S(tau) = tau + 1/2 on L8.
(1) t(tau+1/2) = -t/(1-8t) and x(tau+1/2) = -x/(1-32x), h8(tau+1/2) = -h8(tau) at random points;
    exact check of t(-q)(1-8t(q)) + t(q) = 0 as q-series.
(2) tau_{z'} = tau_{z0} + 1/2 for z' = -z0/(1-32 z0): the five rational/quadratic pairs (h8 values).
(3) G^eps(tau_{-1/32}, u_-) = G_2(tau_{1/64}, a) - G_2(tau_{1/64}, W'a), a = sqrt(-2)/4, W' = S^-1 W_8 S,
    and both = log(1+sqrt2)/sqrt3 (lattice sums, cut-off 3e4)."""
import importlib.util, sys, os
from fractions import Fraction as Fr
from mpmath import mp, mpc
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = sys.argv[:1]
s2 = importlib.util.spec_from_file_location('h', os.path.join(HERE, 'l8_green_identification.py')); H = importlib.util.module_from_spec(s2); s2.loader.exec_module(H)
mp.dps = 30
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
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
h8 = lambda u: eta(4*u)**12/(eta(2*u)**4*eta(8*u)**8)
for u in [mpc(0.13, 0.41), mpc(-0.31, 0.77)]:
    t, t2 = tf(u), tf(u+0.5); x, x2 = xf(u), xf(u+0.5)
    say('(1) at', mp.nstr(u, 3), ': |t(tau+1/2)+t/(1-8t)| =', mp.nstr(abs(t2+t/(1-8*t)), 3), ' |x(tau+1/2)+x/(1-32x)| =', mp.nstr(abs(x2+x/(1-32*x)), 3), ' |h8(tau+1/2)+h8| =', mp.nstr(abs(h8(u+0.5)+h8(u)), 3))
# exact q-series check
N = 60
def etaprod(ex, N):
    r = [0]*N; r[0] = 1
    for d, e in ex.items():
        for n in range(1, N):
            if d*n >= N: break
            for _ in range(abs(e)):
                if e > 0:
                    for i in range(N-1, d*n-1, -1): r[i] -= r[i-d*n]
                else:
                    for i in range(d*n, N): r[i] += r[i-d*n]
    return r
tq = [0]+etaprod({1: 4, 2: -10, 4: 2, 8: 4}, N-1)          # t = q * prod
tm = [c*(-1)**i for i, c in enumerate(tq)]                  # t(-q)
def mul(a, b): return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(N)]
lhs = [a+b for a, b in zip(mul(tm, [1 if i == 0 else 0 for i in range(N)]), tq)]
lhs = [a-8*b+c for a, b, c in zip(tm, mul(tm, tq), tq)]
say('(1) t(-q)(1-8t) + t = 0 to q^%d:' % (N-1), all(c == 0 for c in lhs))
pairs = [('1/64', '-1/32'), ('-1/128', '1/160'), ('-1/768', '1/800'), ('1/1600', '-1/1568'), ('-1/156800', '1/156832')]
for z0, z1 in pairs:
    a = Fr(z0); b = -a/(1-32*a)
    say(f'(2) z0 = {z0}: -z0/(1-32 z0) = {b}', b == Fr(z1))
t64 = 1j*mp.sqrt(6)/4; t32 = t64+mp.mpf(1)/2
um = mp.mpf(1)/2+1j*mp.sqrt(2)/4; up = -mp.mpf(1)/6+1j*mp.sqrt(2)/12
a = 1j*mp.sqrt(2)/4; Wa = -(4*a+3)/(8*a+4)
say('(2) x(tau_{1/64}+1/2) =', mp.nstr(xf(t64+0.5), 15))
T = 3e4
lhs = H.G2(t32, um, T)-H.G2(t32, up, T); rhs = H.G2(t64, a, T)-H.G2(t64, Wa, T)
say('(3) G^eps(tau_{-1/32},u_-) = %.10f, G_2(tau_{1/64},a) - G_2(tau_{1/64},W\'a) = %.10f, log(1+sqrt2)/sqrt3 = %.10f' % (lhs, rhs, float(mp.log(1+mp.sqrt(2))/mp.sqrt(3))))
open(os.path.join(HERE, '..', 'data/anomalous/families/motz/l8_green_involution.txt'), 'w').write('\n'.join(out)+'\n')
