"""The level-8 lattice at 2 with its O_F-structure through the two CM points, and the Weil representation
of SL_2(O_{F_2}) on S((L^-)'/L^-), computed EXACTLY in the group ring Z[Z/P] (P = 2^PE), reduced mod
Phi_P at the end. Generalizes scripts/kappa_p2/p2t.py."""
from base import *
import numpy as np, sympy as sp
def tom(c): return [[Fr(c[0]), Fr(c[1])], [Fr(c[2]), Fr(c[3])]]
def tov(z): return [z[0][0], z[0][1], z[1][0], z[1][1]]
def det2(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def mm(a, b): return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
s1 = [[Fr(0), Fr(-2*M)], [Fr(16), Fr(0)]]          # tau_z = i sqrt(m/8): s1^2 = -32m
s2 = [[Fr(8), Fr(-6)], [Fr(16), Fr(-8)]]           # u_-: 8 tau^2 - 8 tau + 3, s2^2 = -32
def J(z): return mm(mm(s1, z), s2)
def Bq(a, b):
    za, zb = tom(a), tom(b); zs = [[za[i][j]+zb[i][j] for j in range(2)] for i in range(2)]
    return det2(zs)-det2(za)-det2(zb)
def Qq(a): return det2(tom(a))
def Jv(a): return tov(J(tom(a)))
SGNJ = int(os.environ.get('SGNJ', '1'))
def sqm(a): return [SGNJ*x/32 for x in Jv(a)]         # J^2 = 1024 m
def omega1(a): s = sqm(a); return [(a[i]+s[i])/2 for i in range(4)]
def Oact_vec(beta, a): s = sqm(a); return [beta.x*a[i]+beta.y*s[i] for i in range(4)]
def Mat(cols): return sp.Matrix([[sp.Rational(c[i].numerator, c[i].denominator) for c in cols] for i in range(4)])
BL = [[Fr(x) for x in c] for c in ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 8, 0], [0, 0, 0, 1])]
BmL = Mat(BL); BmLinv = BmL.inv()
def coordsL(Binv, a):
    v = Binv*sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in a])
    return [Fr(int(sp.fraction(t)[0]), int(sp.fraction(t)[1])) for t in v]
def inL(Binv, a): return all(v2(c) >= 0 for c in coordsL(Binv, a))
# check: sqrt m squares to m on the lattice, and J commutes with nothing odd
_t = [Fr(1), Fr(2), Fr(3), Fr(5)]
assert [x for x in sqm(sqm(_t))] == [M*x for x in _t]
# L^- = {z in L : omega1 z in L}
KL = 5
cand = []
for c in itertools.product(range(2**KL), repeat=4):
    z = [sum(Fr(c[j])*BL[j][i] for j in range(4)) for i in range(4)]
    if inL(BmLinv, omega1(z)): cand.append(z)
from sympy.matrices.normalforms import hermite_normal_form
gens = cand+[[2**KL*x for x in b] for b in BL]
G = sp.Matrix([[sp.Rational(g[i].numerator, g[i].denominator) for g in gens] for i in range(4)])
H = hermite_normal_form(G)
H = H[:, [j for j in range(H.shape[1]) if any(H[i, j] != 0 for i in range(4))]]
Lm = [[Fr(int(H[i, j])) for i in range(4)] for j in range(H.shape[1])]
BmLm = Mat(Lm); BmLminv = BmLm.inv()
assert all(inL(BmLminv, omega1(b)) for b in Lm)
Gram = sp.Matrix([[sp.Rational(Bq(a, b).numerator, Bq(a, b).denominator) for b in Lm] for a in Lm])
detG = Gram.det()
indexLm = abs(BmLm.det()/BmL.det())
# D = (L^-)'/L^-
A_ = int(os.environ.get('AEXP', '4'))
D = []
for c in itertools.product(range(2**A_), repeat=4):
    z = [sum(Fr(c[j], 2**A_)*Lm[j][i] for j in range(4)) for i in range(4)]
    if all(v2(Bq(z, b)) >= 0 for b in Lm): D.append(z)
assert len(D) == abs(detG), (len(D), detG)
def keyD(z):
    cc = coordsL(BmLminv, z)
    return tuple(res(x*2**A_, 2**(A_+6)) % (2**A_) for x in cc)
idx = {keyD(z): i for i, z in enumerate(D)}
nD = len(D)
def trQa(beta, z): return beta.x*Qq(z)+beta.y*Bq(sqm(z), z)/2
def frac2(q):
    q = Fr(q)
    if v2(q) >= 0: return Fr(0)
    k = -v2(q); n = q.numerator; d = q.denominator; d_odd = d >> k
    return Fr((n*pow(d_odd, -1, 2**k)) % (2**k), 2**k)
lev = 0
while not all(v2((2**lev)*trQa(b, z)) >= 0 for b in Ob for z in D): lev += 1
