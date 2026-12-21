"""Calibration of the constant in thm:L8archlog2 on the CM pair (rho, i/2), discriminants -3 and -16, on X_0(4)^2.

Same real field F = Q(sqrt3), E = F(i), same input F of lem:L8archinput(c), same alpha-sign convention (the plane
w(rho, i/2) is the (+sqrt3)-eigenspace of z -> s1 z s2/4, alpha = (6 - 5 sqrt3)/12 < 0 there).
Numerics: D = G_4(rho, i/2) - G_4(rho'', i/2), rho'' = -1/2 + i/(2 sqrt3) the F-conjugate point (Eichler formula).
Eisenstein side: the same bookkeeping as for P1 (sum over lambda = 1/2 + b sqrt3, Diff, tilde W), which predicts
D = 3 sqrt3 * sum_lambda b tilde W_lambda log N(p). The ratio numerics/prediction is the convention factor.
"""
import os, sys
os.environ['PAIR'] = 'R2'
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from conjB_L8_archimedean_whittaker_lib import Local, whittaker_coeffs
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
L2 = Local(2, 6); L3 = Local(3, 4)
rows = []
for k in range(-55, 56):
    b = Fr(k, 192)
    if 3 * b * b >= Fr(1, 4): continue
    c2, _ = whittaker_coeffs(L2, Fr(1, 2), b, 8)
    if not any(c2): continue
    c3, _ = whittaker_coeffs(L3, Fr(1, 2), b, 8)
    if not any(c3): continue
    rows.append((b, c2, c3))
    pr('b =', b, ' W_2:', [str(x) for x in c2[:5]], ' W_3:', [str(x) for x in c3[:4]])
def hil(a, b, p):   # Hilbert symbol (a, -1)_p for rational a, p = 2 or odd
    a = Fr(a); n, d = a.numerator, a.denominator; v = 0
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    if p == 2:
        u = (n * d) % 8; return -1 if (u % 4) == 3 else 1
    return (-1 if p % 4 == 3 else 1) ** (v % 2)
Na = Fr(-13, 48)
tot = {}
import math
for b, c2, c3 in rows:
    Nl = Fr(1, 4) - 3 * b * b; x = Nl / Na
    W2 = Fr(2, 3) * sum(c2)                 # |D_E/D_F|_2^{-1/2}=2, L(1,chi_2)=2/3 (inert), vol(O_2)=1/2
    W3 = Fr(3, 4) * sum(c3)                 # sqrt3 * L(1,chi_3)=3/4 (inert) * 3^{-1/2}
    d2 = Fr(2, 3) * (-sum(k * c for k, c in enumerate(c2)))
    d3 = Fr(3, 4) * (-sum(k * c for k, c in enumerate(c3)))
    diff = []
    if hil(x, -1, 2) == -1: diff.append(2)
    if hil(x, -1, 3) == -1: diff.append(3)
    num = Nl.numerator; rest = {}
    for p in range(5, 100):
        while num % p == 0: num //= p; rest[p] = rest.get(p, 0) + 1
    # 11 splits in F and is inert in E/F (11 = 3 mod 4): the place dividing lambda is in Diff (ord 1)
    for p, kk in rest.items():
        if p % 4 == 3 and kk % 2 == 1: diff.append(p)
    if len(diff) != 1: pr('   b =', b, 'Diff =', diff, '-> a = 0'); continue
    p0 = diff[0]
    fac = {2: (d2 if p0 == 2 else W2), 3: (d3 if p0 == 3 else W3)}
    other = 1
    for p, kk in rest.items():
        other *= Fr(kk + 1, 2) if p == p0 else 1
    tW = 4 * fac[2] * fac[3] * other
    pr('   b =', b, 'Diff =', diff, ' tilde W =', tW)
    tot[p0] = tot.get(p0, 0) + b * tW
pr('sum_lambda b tilde W log N(p) =', ' + '.join('(%s) log %d' % (v, p) for p, v in tot.items()))
sys.argv = ['lib', '100', '500']
from conjB_L8_archimedean_eichler_lib import G4, mp, mpf, mpc, sqrt, log, nstr
rho = mpc(-mpf(1) / 2, sqrt(mpf(3)) / 2); i2 = mpc(0, mpf(1) / 2)
g1, _, _ = G4(rho, i2)                              # Im rho = 0.866 > ht(i/2) = 0.5
W4 = lambda z: -1 / (4 * z); T = lambda z: z + mpf(1) / 2
rho2 = mpc(-mpf(1) / 2, 1 / (2 * sqrt(mpf(3))))
# move (rho'', i/2) by tau -> -1/(4(tau+1/2)): i/2 -> ..., then use the higher point as z
A = W4(T(rho2)); B = W4(T(i2))
g2, _, _ = G4(A, B) if A.imag > B.imag else G4(B, A)
D = (g1 - g2).real
pred = 3 * sqrt(3) * sum(float(v) * 0 + mpf(v.numerator) / v.denominator * log(p) for p, v in tot.items())
pr('numerical D =', nstr(D, 60))
pr('sqrt3*D - log(11/27) =', nstr(sqrt(3) * D - log(mpf(11) / 27), 5))
pr('bookkeeping prediction =', nstr(pred, 30), '  ratio numerical/prediction =', nstr(D / pred, 30))
open(os.path.join(here, '..', 'data', 'anomalous', 'outside', 'conjB_L8_archimedean_calibrate.txt'), 'w').write('\n'.join(out) + '\n')
