#!/usr/bin/env python3
"""Round 10 (obs:L8unitterm): the unit coefficient U(n) of local2_rule.py against h(-8n)/2 = #Heeg_8(-32n)/8.
Prints n, U(n), h(-8n)/2, U(n) - h(-8n)/2, and whether n has a prime term (if not, U(n) does not depend on the choice of generators)."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(HERE, 'local2_rule.py')}
exec(open(os.path.join(HERE, 'local2_rule.py')).read().split('for n in sorted(data):')[0], g)
import cypari2
pari = cypari2.Pari()
for n in sorted(g['data']):
    if n % 4 != 3: continue
    T = g['terms'](n)
    U = (g['data'][n]/8 - sum(k*c*g['Lstar'](p) for k, m, p, c in T))/g['u']
    h = int(pari('qfbclassno(%d)' % (-8*n)))
    print('n = %3d: U(n) = %s, h(-8n)/2 = %d, U - h/2 = %s, prime terms: %s' % (n, g['nstr'](U, 7), h//2, g['nstr'](U - h//2, 4), 'yes' if T else 'no'))
