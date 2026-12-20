"""O_F-module structure of L^- and an orthogonal O-basis for the F-valued form Q_alpha."""
from lat import *
def Qa(z):   # Q_alpha(z) in F with tr(beta Q_alpha) = trQa(beta, z)
    return K(Qq(z)/2, Bq(sqm(z), z)/(4*M))
def Ba(x, y): s = [x[i]+y[i] for i in range(4)]; return Qa(s)-Qa(x)-Qa(y)
def omv(z): return omega1(z)
def vF(a):   # 2-adic valuation on F_2 = Q_4 (2 inert): v2 of the norm / 2
    return v2(a.N())//2 if a.N() != 0 else 99
# sanity: O-bilinearity of Ba
import random
random.seed(1)
for _ in range(5):
    x = random.choice(Lm); y = random.choice(Lm)
    assert Ba(omv(x), y) == K(Fr(1, 2), Fr(1, 2))*Ba(x, y), 'not O-bilinear'
    assert trQa(K(1), x) == Qq(x)
def det4(vs):
    return sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in coordsL(BmLminv, v)] for v in vs]).det()
# find O-basis f1, f2 of L^-
basis = None
for f1 in Lm:
    for f2 in Lm:
        d = det4([f1, omv(f1), f2, omv(f2)])
        if d != 0 and v2(Fr(int(sp.fraction(d)[0]), int(sp.fraction(d)[1]))) == 0:
            basis = (f1, f2); break
    if basis: break
if basis is None:
    for c in itertools.product(range(2), repeat=4):
        f2 = [sum(Fr(c[j])*Lm[j][i] for j in range(4)) for i in range(4)]
        for f1 in Lm:
            d = det4([f1, omv(f1), f2, omv(f2)])
            if d != 0 and v2(Fr(int(sp.fraction(d)[0]), int(sp.fraction(d)[1]))) == 0:
                basis = (f1, f2); break
        if basis: break
f1, f2 = basis
g11, g12, g22 = Ba(f1, f1), Ba(f1, f2), Ba(f2, f2)
if __name__ == '__main__':
    print('m', M, 'O-basis found; v(B(f1,f1)), v(B(f1,f2)), v(B(f2,f2)) =', vF(g11), vF(g12), vF(g22))
    print(' g11', g11, ' g12', g12, ' g22', g22)
