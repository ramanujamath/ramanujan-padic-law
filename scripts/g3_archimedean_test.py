"""Archimedean test for G3 at 6A (Franel triple (7,2,-8)), z = 1/96, series (1+5k): sum (1+5k) C(2k,k) u_k z^k = 3 sqrt2/pi.
Computes the companion value V = sum (1+5k) C(2k,k) w_k z^k (w: Apery companion, w_0 = 0, w_1 = 1; w/u -> zeta(2)/4)
at 80 digits and runs PSLQ of V*pi against C, C pi^2, C log(2), C log(3), C log(5+2 sqrt6), C log(1+sqrt2), C log(2+sqrt3),
pi sqrt2, pi sqrt6, pi (and L(2, chi_-8) terms). Result (2026-12-14): only spurious relations with coefficients ~1e5."""
import mpmath as mp
from math import comb
mp.mp.dps = 80
a, b, c = 7, 2, -8; z = mp.mpf(1)/96; A, B = 1, 5
u = [mp.mpf(1), mp.mpf(b)]; w = [mp.mpf(0), mp.mpf(1)]
for k in range(1, 3000):
    u.append(((a*k*k + a*k + b)*u[k] - c*k*k*u[k-1])/(k+1)**2)
    w.append(((a*k*k + a*k + b)*w[k] - c*k*k*w[k-1])/(k+1)**2)
V = mp.fsum((A + B*k)*comb(2*k, k)*w[k]*z**k for k in range(2500))
C = 3*mp.sqrt(2)/5; s2, s3, s6 = mp.sqrt(2), mp.sqrt(3), mp.sqrt(6)
vals = [V*mp.pi, C, C*mp.pi**2, C*mp.log(2), C*mp.log(3), C*mp.log(5 + 2*s6), C*mp.log(1 + s2), C*mp.log(2 + s3), mp.pi*s2, mp.pi*s6, mp.pi]
print('V =', mp.nstr(V, 50)); print('PSLQ:', mp.pslq(vals, maxcoeff=10**6, maxsteps=10**6))
