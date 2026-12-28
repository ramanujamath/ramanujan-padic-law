"""Geometry of x: X_0(6) -> P^1 for (10,3,9): the collision primes of the setting of sec:inert,
thread "T1 at inert primes for (10,3,9) and L9", round 1 (2026-12-28).

Checks exactly that, for each of the eight (10,3,9) series with rational W_z, every prime p >= 5 at which the
four points of Z_z = x^{-1}(z) fail to be pairwise distinct modulo p, or meet the cusps, the poles u_pm
(t = pm 1/3) or the ramification points (fixed points of W_2, W_6), divides 6 A B num(z) den(z) num(P(z)) den(P(z)).
So the distinctness condition in the setting of sec:inert is implied by p prime to 6AB and to the numerators and
denominators of z and P(z).
"""
from sympy import symbols, Rational, factor, resultant, discriminant, Poly, factorint, together, numer, diff, simplify, expand
t = symbols('t')
a, c = 10, 9
x = t*(1-a*t+c*t**2)/(1-c*t**2)**2
P = lambda X: 1-4*a*X+16*c*X**2
N = factor(numer(together(diff(x, t))))
print("numerator of dx/dt:", N, "  P(x(t))(1-9t^2)^4 - N^2 =", simplify(P(x)*(1-c*t**2)**4 - expand(N)**2))
cusp = t*(1-a*t+c*t**2); pole = 1-c*t**2; ram = expand(N)
special = expand(ram*cusp*pole)
bad = set()
for u, v in [(ram, cusp), (ram, pole), (cusp, pole)]:
    bad |= set(factorint(resultant(u, v, t)))
for u in (ram, cusp, pole):
    bad |= set(factorint(discriminant(u, t))) | set(factorint(Poly(u, t).LC()))
print("special points collide only at:", sorted(bad))
S8 = [(Rational(1, 100), 3, 16), (Rational(1, 324), 13, 80), (Rational(1, 39204), 899, 9520), (Rational(-1, 108), 13, 56),
      (Rational(-1, 2700), 253, 1976), (Rational(-1, 24300), 2239, 22568), (Rational(-1, 12), 3, 8), (Rational(1, 54), 1, 5)]
for z, A, B in S8:
    Fz = Poly(z.q*t*(1-a*t+c*t**2) - z.p*(1-c*t**2)**2, t)
    col = set(factorint(discriminant(Fz.as_expr(), t))) | set(factorint(resultant(Fz.as_expr(), special, t))) | set(factorint(Fz.LC()))
    data = set(factorint(P(z).p)) | set(factorint(P(z).q)) | set(factorint(z.q)) | set(factorint(abs(z.p))) | set(factorint(A*B)) | {2, 3}
    print("z=%s P(z)=%s: collision primes outside the data: %s" % (z, P(z), sorted(q for q in col if q not in data and q > 0)))
