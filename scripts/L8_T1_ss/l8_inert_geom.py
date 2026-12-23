"""Geometry of x: X_0(8) -> P^1 for L8, used in the L8 inert chain (prop:L8inertchain).

Checks, exactly:
  (1) N(t) = numerator of dx/dt factors as (1-16t+32t^2)(1-8t+32t^2) up to sign/normalisation,
      so the ramification points of x off the poles are the fixed points of W_8 and W_8 m;
  (2) P(x(t)) (1-32t^2)^4 = N(t)^2;
  (3) the t-coordinates of cusps (0, inf, 1/4, 1/8), poles (1-32t^2=0) and the four
      ramification points are pairwise distinct modulo every prime p >= 3
      (all resultants/discriminants are supported on {2});
  (4) for each of the five rational L8 series, the primes p < 200 at which the four points
      of Z_z = x^{-1}(z) fail to be pairwise distinct and distinct from cusps, poles and
      ramification points modulo p, or p | D_z P(z) num(z) den(z).
"""
from sympy import symbols, Rational, factor, resultant, discriminant, Poly, factorint, together, numer, diff, simplify, primerange, sqrt
t = symbols('t')
a, c = 12, 32
x = t*(1-a*t+c*t**2)/(1-c*t**2)**2
P = lambda X: 1-48*X+512*X**2
N = factor(numer(together(diff(x, t))))
print("numerator of dx/dt:", N)
print("P(x(t))(1-32t^2)^4 - N^2 =", simplify(P(x)*(1-c*t**2)**4 - N**2))
W8 = 1-16*t+32*t**2      # fixed points of W_8:  t=(2+-sqrt2)/8
W8m = 1-8*t+32*t**2      # fixed points of W_8 m: t=(1+-i)/8
cusp = t*(1-4*t)*(1-8*t)
pole = 1-c*t**2
polys = {'W8': W8, 'W8m': W8m, 'cusp': cusp, 'pole': pole}
bad = set()
names = list(polys)
for i, u in enumerate(names):
    d = discriminant(polys[u], t)
    print("disc", u, factorint(d)); bad |= set(factorint(d))
    for v in names[i+1:]:
        r = resultant(polys[u], polys[v], t)
        print("res", u, v, factorint(r)); bad |= set(factorint(r))
# leading coefficients (t = infinity is a cusp): degrees 2 polys with leading coeff 32 -> only 2
print("primes where the 10 special points collide (t=inf included via leading coeffs):", sorted(bad | {2}))

series = {Rational(1,64): (1,6,-4), Rational(1,1600): (61,462,-4*... if False else None)} if False else None
S5 = [(Rational(1,64), 1, 6), (Rational(1,1600), 61, 462), (Rational(-1,128), 7, 30),
      (Rational(-1,768), 11, 70), (Rational(-1,156800), 2081, 24882)]
special = W8*W8m*cusp*pole
for z, A, B in S5:
    Fz = Poly(z.q*t*(1-a*t+c*t**2) - z.p*(1-c*t**2)**2, t)
    d = discriminant(Fz.as_expr(), t)
    r = resultant(Fz.as_expr(), special, t)
    lead = Fz.LC()
    bads = set(factorint(d)) | set(factorint(r)) | set(factorint(lead)) | set(factorint(P(z).p)) | set(factorint(P(z).q)) | set(factorint(z.q)) | set(factorint(A*B))
    print("z=%s: excluded primes (data, collisions):" % z, sorted(q for q in bads if q < 10**6))

print("-- collision primes alone (disc of F_z, resultant with special points, leading coeff), and P(z):")
for z, A, B in S5:
    Fz = Poly(z.q*t*(1-a*t+c*t**2) - z.p*(1-c*t**2)**2, t)
    d = factorint(discriminant(Fz.as_expr(), t)); r = factorint(resultant(Fz.as_expr(), special, t))
    print(z, "disc:", d, "res:", r, "lead:", factorint(Fz.LC()), "P(z):", P(z), "AB:", factorint(A*B))
