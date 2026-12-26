"""Round 33 (prop:Elawclosed(1)): kappa_j = -(8/3) j^3 sigma_j + (28/3) j^3 sigma_{j-1}, exactly, for 1<=j<=J, with
kappa_j = 4 j^3 sigma_{j-1} + sum_l C(j,l)^3 (2j/3 - j l (j-l) b_{j,l} - 2j(2l-j)(H_l-H_{j-l})), b_{j,l}=H2_l+H2_{j-l}+3(H_l-H_{j-l})^2,
sigma the unsigned second Franel solution (sigma_0=0, sigma_1=1).  Usage: python3 kappa_check.py J"""
import sys
from fractions import Fraction as Fr
from math import comb
J = int(sys.argv[1]) if len(sys.argv) > 1 else 300
sg = [Fr(0), Fr(1)]
for k in range(2, J + 1): sg.append(((7 * k * k - 7 * k + 2) * sg[k - 1] + 8 * (k - 1)**2 * sg[k - 2]) / (k * k))
H = [Fr(0)]; H2 = [Fr(0)]
for t in range(1, J + 1): H.append(H[-1] + Fr(1, t)); H2.append(H2[-1] + Fr(1, t * t))
ok = True
for j in range(1, J + 1):
    tot = 4 * j**3 * sg[j - 1]
    for l in range(j + 1):
        dH = H[l] - H[j - l]; b = H2[l] + H2[j - l] + 3 * dH * dH
        tot += comb(j, l)**3 * (Fr(2 * j, 3) - j * l * (j - l) * b - 2 * j * (2 * l - j) * dH)
    if tot != -Fr(8, 3) * j**3 * sg[j] + Fr(28, 3) * j**3 * sg[j - 1]: ok = False; print('fails at', j); break
print('kappa closed form for 1<=j<=%d: %s' % (J, ok))
