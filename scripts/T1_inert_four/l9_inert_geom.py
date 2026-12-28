"""Geometry of x: X_0(9) -> P^1 for L9 = (9,3,27), used in the L9 inert chain (prop:L9inertchain),
thread "T1 at inert primes for (10,3,9) and L9", round 1 (2026-12-28).  Analogue of scripts/L8_T1_ss/l8_inert_geom.py.

Checks, exactly:
  (1) N(t) = numerator of dx/dt and P(x(t)) (1-27t^2)^4 = N(t)^2, P(x) = 1-36x+432x^2;
  (2) N(t) = (27 beta t^2 - 2t + beta)(27 beta' t^2 - 2t + beta') up to a constant, beta = 1/6 - sqrt(-3)/18,
      i.e. the ramification points of x off the poles are the fixed points of A: t -> (-t+beta)/(1-27 beta t)
      and of B = conj(A) (Lemma famgeom(c));
  (3) the t-coordinates of the cusps (t = 0, inf, roots of 1-9t+27t^2), the poles (1-27t^2 = 0) and the four
      ramification points are pairwise distinct modulo every prime p >= 5 (all resultants and discriminants
      are supported on {2,3});
  (4) for each of the three rational L9 series: the primes at which the four points of Z_z = x^{-1}(z) fail to be
      pairwise distinct and distinct from the cusps, poles and ramification points modulo p (discriminant and
      leading coefficient of F_z, resultant with the special points), with the prime factors of z, P(z), A, B.
"""
from sympy import (symbols, Rational, factor, resultant, discriminant, Poly, factorint, together, numer, diff,
                   simplify, sqrt, expand, I)
t = symbols('t')
a, c = 9, 27
x = t*(1-a*t+c*t**2)/(1-c*t**2)**2
P = lambda X: 1-4*a*X+16*c*X**2
N = factor(numer(together(diff(x, t))))
print("numerator of dx/dt:", N)
print("P(x(t))(1-27t^2)^4 - N^2 =", simplify(P(x)*(1-c*t**2)**4 - expand(N)**2))
beta = Rational(1, 6) - sqrt(-3)/18
fixA = 27*beta*t**2 - 2*t + beta
fixB = 27*beta.conjugate()*t**2 - 2*t + beta.conjugate()
prod = expand(fixA*fixB)
print("fixA*fixB =", factor(prod), "; ratio N/(fixA fixB) =", simplify(expand(N)/prod))
A_map = lambda T: (-T+beta)/(1-27*beta*T)
print("A fixes x:", simplify(x.subs(t, A_map(t)) - x) == 0)
ram = Poly(prod*Rational(1, 1), t)
ram = Poly(expand(prod/ram.LC()*1), t)   # monic rational quartic
ramZ = Poly(numer(together(ram.as_expr())), t)
print("ramification quartic (integral):", ramZ.as_expr(), factor(ramZ.as_expr()))
cusp = t*(1-a*t+c*t**2)
pole = 1-c*t**2
polys = {'ram': ramZ.as_expr(), 'cusp': cusp, 'pole': pole}
bad = set()
names = list(polys)
for i, u in enumerate(names):
    d = discriminant(polys[u], t)
    print("disc", u, factorint(d)); bad |= set(factorint(d))
    for v in names[i+1:]:
        r = resultant(polys[u], polys[v], t)
        print("res", u, v, factorint(r)); bad |= set(factorint(r))
for u in names:
    lc = Poly(polys[u], t).LC(); print("lead", u, factorint(lc)); bad |= set(factorint(lc))
print("primes where the special points collide (t = inf via leading coefficients):", sorted(bad))
S3 = [(Rational(1, 640332), 58831, 786638), (Rational(-1, 54), 2, 7), (Rational(-1, 243), 26, 133)]
special = expand(ramZ.as_expr()*cusp*pole)
for z, A, B in S3:
    Fz = Poly(z.q*t*(1-a*t+c*t**2) - z.p*(1-c*t**2)**2, t)
    d = factorint(discriminant(Fz.as_expr(), t)); r = factorint(resultant(Fz.as_expr(), special, t))
    lead = factorint(Fz.LC())
    data = set(factorint(P(z).p)) | set(factorint(P(z).q)) | set(factorint(z.q)) | set(factorint(abs(z.p))) | set(factorint(A*B))
    print("z=%s: disc %s res %s lead %s | P(z)=%s, data primes %s" % (z, d, r, lead, P(z), sorted(data)))
    print("   collision primes >= 5 not dividing 6AB num(z) den(z) num/den P(z):",
          sorted(q for q in set(d) | set(r) | set(lead) if q >= 5 and q not in data))
