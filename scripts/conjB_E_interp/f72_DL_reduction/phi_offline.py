"""Round 39 for (17,6,72) (E): rem:phioff in sec/digits.tex.  Block sum off N=0:
Phi(X,Y)=1+sum_{0<r<p} 8^{-r} Gamma(1+X)Gamma(1+Y)/(Gamma(1+X-r)Gamma(1+Y+r)) (-1)^r rho_r(Y)  (rho = deformed unsigned Franel).
Check, exactly, for integers x>=2p: Phi(x-p,-x) = 1 + 8^{1-x} x^2 sum_{i=x-p+1}^{x-1} (-1)^i [C(i-1,p-1)/C(x-1,p-1)] (f_x sigma_{i-1}-sigma_x f_{i-1})."""
from fractions import Fraction as Fr
from math import comb
def rho(w, R):
    r = {-1: Fr(0), 0: Fr(1)}
    for n in range(1, R):
        r[n] = ((7 * (n + w) * (n + w - 1) + 2) * r[n - 1] + 8 * (n + w - 1)**2 * r[n - 2]) / (n + w)**2
    return r
ok = True
for p in (5, 7):
    N = 4 * p
    f = [Fr(1), Fr(2)]; s = [Fr(0), Fr(1)]
    for n in range(2, N + 1):
        f.append(((7 * n * n - 7 * n + 2) * f[-1] + 8 * (n - 1)**2 * f[-2]) / (n * n))
        s.append(((7 * n * n - 7 * n + 2) * s[-1] + 8 * (n - 1)**2 * s[-2]) / (n * n))
    for x in range(2 * p, 4 * p):
        X, Y = x - p, -x; rr = rho(Y, p)
        phi = Fr(1)
        for r in range(1, p):
            fall = Fr(1); rise = Fr(1)
            for l in range(r): fall *= X - l; rise *= Y + 1 + l
            phi += Fr(1, 8**r) * fall / rise * (-1)**r * rr[r]
        rhs = 1 + Fr(x * x, 8**(x - 1)) * sum((-1)**i * Fr(comb(i - 1, p - 1), comb(x - 1, p - 1)) * (f[x] * s[i - 1] - s[x] * f[i - 1]) for i in range(x - p + 1, x))
        ok &= phi == rhs
print('phi_offline.py: exact block formula for Phi(x-p,-x), p=5,7, 2p<=x<4p:', ok)
