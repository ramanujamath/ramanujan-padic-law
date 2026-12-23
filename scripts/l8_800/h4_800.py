#!/usr/bin/env python3
"""L8 at z = 1/800 (obs:L8m800): values of the Hauptmodul h_4 = (eta(tau)/eta(4 tau))^8 at the coordinates of the four
level-4 pairs of four_values_800.py; minimal polynomials and the field they generate (Q(sqrt2, sqrt3)).
Usage: python3 h4_800.py -> data/anomalous/families/motz/l8_800_h4.txt"""
import cypari2, os
p = cypari2.Pari(); p.allocatemem(10 ** 9); p.set_real_precision(120)
p('h4(z)=(eta(z,1)/eta(4*z,1))^8')
pts = {'1': ('1+sqrt(-18)/2', 'sqrt(-2)/2'), 'sigma': ('-1/(2*(1+sqrt(-18)/2))', '(sqrt(-2)/2)/(sqrt(-2)+1)'),
       'rho sigma': ('(1+sqrt(-18)/2)/2', 'sqrt(-2)/4'), 'rho': ('-1/(4*(1+sqrt(-18)/2))', '(sqrt(-2)/2+1)/2')}
out = []
for k, (a, b) in pts.items():
    for nm, z in (('first', a), ('second', b)):
        val = p(f'h4({z})'); pol = p(f'algdep({val},4)')
        out.append(f'{k:10s} {nm:6s} h4 = {p(f"real({val})*1.")}  imag {p(f"abs(imag({val}))<1e-80")}  min poly {pol}  field {p(f"polredabs({pol})")}')
txt = '\n'.join(out); print(txt)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'anomalous', 'families', 'motz', 'l8_800_h4.txt'), 'w').write(txt + '\n')
