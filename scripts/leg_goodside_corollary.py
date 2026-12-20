#!/usr/bin/env python3
"""cor:leggoodside: the twelve good-side congruences of rem:legclassical(3) at the primes the Coleman chain leaves out.

The chain (thm:legchain at split p, thm:leginert at inert p, cor:legremain, cor:legunitexact with thm:legmot) gives
Conjecture A, hence (prop:legtransport(3), cor:rholeg) the congruence of rem:legclassical(3), at every admissible prime
p >= 7 prime to M_z = lam * num, den of z and 1 - lam z * A * B * D_z * (leading coefficient and discriminant of
F_z(t) = den(z) t(1-t) + (lam/4) num(z) (1-2t)^2).  This script lists, for each series, the admissible primes not covered
(p = 5, and admissible primes dividing M_z) and checks the congruence there directly, with Sigma_p computed from its
definition (exact rationals, scripts/leg_goodside_classical.py).  It also re-checks every admissible prime 5 <= p < PMAX.
Admissible = as in leg_goodside_classical.py (p prime to z, 1 - lam z, alpha, beta, a0, b0, and the S-unit logs defined).
Output: data/anomalous/outside/leg_goodside_corollary.txt
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from leg_goodside_classical import SER, setup, Sigma, rp, fits, md

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 60
F = fits()
F[53] = {'unit[3]=x + 2': Fr(1)}
F[56] = {'unit[2]=x + 1': Fr(3)}
DZ = {53: -48, 54: -64, 55: -112, 56: -24, 57: -3, 58: -48, 59: -51, 60: -60, 61: -75, 62: -123, 63: -147, 64: -267}
t = sp.Symbol('t')
out = []
def log(s): print(s, flush=True); out.append(s)
allok = True
for i in sorted(SER):
    f, z, A, B, D, c, lam, w0, al, be, a0, b0, mu = setup(i)
    Fz = sp.Poly(sp.expand(z.denominator*t*(1-t) + (lam//4)*z.numerator*(1-2*t)**2), t)
    M = abs(lam*z.numerator*z.denominator*(1-lam*z).numerator*(1-lam*z).denominator*A*B*DZ[i]*Fz.LC()*sp.discriminant(Fz))
    eps = (lambda p: sp.kronecker_symbol(-4, p)) if f == 'L32' else (lambda p: sp.kronecker_symbol(-3, p))
    def admissible(p):
        if any(x % p == 0 for x in (z.numerator, z.denominator, (1-lam*z).numerator, (1-lam*z).denominator,
                                    al.numerator, al.denominator, be.numerator, a0, b0)):
            return False
        return rp(F[i], p) is not None
    def check(p):
        X = sp.kronecker_symbol(D, p)*rp(F[i], p)
        leg = sp.jacobi_symbol(md(1-lam*z, p), p)
        pred = md(Fr(-lam)/(8*c*z*mu), p)*X*eps(p)*leg % p
        return Sigma(i, p) == pred
    left = sorted(set([p for p in sp.factorint(M) if p >= 5] + [5]))
    left = [p for p in left if admissible(p)]
    res = {p: check(p) for p in left}
    small = [p for p in sp.primerange(5, PMAX) if admissible(p)]
    rs = sum(check(p) for p in small)
    allok &= all(res.values()) and rs == len(small)
    log(f"{i} {f} z={z}: primes left by the chain (admissible): {left} -> {['ok' if res[p] else 'FAIL' for p in left]}; "
        f"all admissible 5<=p<{PMAX}: {rs}/{len(small)}")
log("all checks pass: %s" % allok)
here = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(here, '..', 'data', 'anomalous', 'outside', 'leg_goodside_corollary.txt'), 'w').write("\n".join(out)+"\n")
