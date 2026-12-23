"""Galois labels of the four level-4 values: rho = the automorphism of H = Q(sqrt2,sqrt3,i) with sqrt3 -> -sqrt3, sqrt2 fixed
(proof of thm:L8archlog2 (a)); which of P2, sigma P2 is nu(rho P1), nu(tau) = 1/2 - 1/(4 tau)."""
import h4_orbit as H
from mpmath import mpf, sqrt, nstr, mpc
t3s = mpf(3)/7 + 1j*sqrt(6)/14; te = 1j/sqrt(mpf(2))
nu = lambda z: mpf(1)/2 - 1/(4*z)
a = (H.hval(nu(t3s)), H.hval(nu(te)))
print('h4(rho P1) =', nstr(H.hval(t3s).real, 15), nstr(H.hval(te).real, 15), '  expected 544+384r2-320r3-224r6 =', nstr(544+384*sqrt(2)-320*sqrt(3)-224*sqrt(6), 15))
print('nu(rho P1):', nstr(a[0].real, 15), nstr(a[1].real, 15))
for k, v in H.ref.items():
    if abs(v[0]-a[0]) + abs(v[1]-a[1]) < mpf(10)**-20: print('nu(rho P1) ~', k)
