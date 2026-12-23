"""h_4-values of the coordinates of the four level-4 pairs for z0 = 1/1600 (t = sqrt(-22)/2), identified with findpoly."""
import h4_orbit as H
from mpmath import mp, mpf, sqrt, findpoly, nstr, identify
mp.dps = 40
t = 1j*sqrt(mpf(22))/2; te = H.te
pts = {'t': t, '-1/(2t)': -1/(2*t), 't/2': t/2, '-1/(4t)': -1/(4*t), 'te': te, 'te/(2te+1)': te/(2*te+1), 'te/2': te/2, '(te+1)/2': (te+1)/2}
for k, z in pts.items():
    h = H.hval(z).real
    print(k, nstr(h, 25), findpoly(h, 4, maxcoeff=10**12), identify(h, ['sqrt(2)', 'sqrt(11)', 'sqrt(22)']))
