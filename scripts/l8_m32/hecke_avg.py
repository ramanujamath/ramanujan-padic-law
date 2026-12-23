#!/usr/bin/env python3
"""Round 8 (obs:L8hecke): Hecke-twisted doubly twisted averages.
V(n) as in eis_test.py; V^{(p)}(n) = sum_z chi_{-8}(z) sum_w chi_{-4}(w) sum_{w' in T_p w} G_2(z, w'),
T_p w = {p w, (w+b)/p : 0 <= b < p} (p odd prime, p not dividing 8).
H_p(n) = p V^{(p)}(n) - a_p V(n), a_p the coefficients of 8.4.a.a = eta(2t)^4 eta(4t)^4 (a_3 = -4, a_5 = -2, a_7 = 24):
the combination that kills the 8.4.a.a component.
Usage: python3 hecke_avg.py p n1 n2 ... [T=...]"""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from l8_green_identification import G2
e = {'__file__': os.path.join(HERE, 'eis_test.py')}
exec(open(os.path.join(HERE, 'eis_test.py')).read().split('for n in map(int, args):')[0].replace("args = [a for a", "args = []; _ = [a for a"), e)
AP = {3: -4, 5: -2, 7: 24, 11: -44, 13: 22}
args = [a for a in sys.argv[1:] if not a.startswith('T=')]
T = float(([a[2:] for a in sys.argv[1:] if a.startswith('T=')] or ['40000'])[0])
p = int(args[0])
for n in map(int, args[1:]):
    D = -32*n; H = e['heegner'](D)
    V = 0.0; Vp = 0.0
    for Q in H:
        A, B, C = Q; z = complex(-B/(2*A), math.sqrt(-D)/(2*A)); s = e['chi'](Q, -8)
        for sg, (_, w) in zip(e['Wsgn'], e['W']):
            V += s*sg*G2(z, w, T)
            Vp += s*sg*sum(G2(z, wp, T) for wp in [p*w] + [(w+b)/p for b in range(p)])
    Hp = p*Vp - AP[p]*V
    r = math.sqrt(n); u = math.log(1+2**0.5)
    print('p = %d, n = %d: sqrt(n) V = %.9f, sqrt(n) V^(p) = %.9f, sqrt(n) H_p = %.9f (/u = %.6f)' % (p, n, r*V, r*Vp, r*Hp, r*Hp/u), flush=True)
