"""Weil representation of SL2(O_F2) on (L^-)'/L^- and the targets lambda(Char(L+mu)) for one CM pair.
PAIR=P1 (forms [2,0,3],[2,0,1], c=8) or P2 ([8,0,3],[8,0,1], c=32); CHIM=1 puts chi_v(u) on m(u)."""
import os, itertools
import numpy as np, sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from base import *
PAIR = os.environ.get('PAIR', 'P1')
CHIM = int(os.environ.get('CHIM', '1'))
SGN = int(os.environ.get('SGN', '1'))
S1, S2, CC = {'P1': ([[0, 6], [-4, 0]], [[0, 2], [-4, 0]], 8), 'P2': ([[0, 6], [-16, 0]], [[0, 2], [-16, 0]], 32)}[PAIR]
def tom(c): return [[Fr(c[0]), Fr(c[1])], [Fr(c[2]), Fr(c[3])]]
def tov(z): return [z[0][0], z[0][1], z[1][0], z[1][1]]
def det2(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def mm(a, b): return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
s1 = [[Fr(x) for x in row] for row in S1]; s2 = [[Fr(x) for x in row] for row in S2]
def Jv(a): return tov(mm(mm(s1, tom(a)), s2))
def Bq(a, b):
    za, zb = tom(a), tom(b); zs = [[za[i][j]+zb[i][j] for j in range(2)] for i in range(2)]
    return det2(zs)-det2(za)-det2(zb)
def Qq(a): return det2(tom(a))
def sqm(a): return [x/CC for x in Jv(a)]
def Oact_vec(beta, a):
    sa = sqm(a); return [beta.x*a[i]+beta.y*sa[i] for i in range(4)]
def Mat(cols): return sp.Matrix([[sp.Rational(c[i].numerator, c[i].denominator) for c in cols] for i in range(4)])
BL = [[Fr(x) for x in c] for c in [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 4, 0], [0, 0, 0, 1]]]
BmL = Mat(BL)
def coordsL(Bm, a):
    v = Bm.LUsolve(sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in a]))
    return [Fr(int(sp.fraction(t)[0]), int(sp.fraction(t)[1])) for t in v]
def inL(Bm, a): return all(v2(c) >= 0 for c in coordsL(Bm, a))
cand = []
for c in itertools.product(range(16), repeat=4):
    z = [sum(Fr(c[j])*BL[j][i] for j in range(4)) for i in range(4)]
    if all(v2(t) >= 0 for t in coordsL(BmL, sqm(z))): cand.append(z)
gens = cand+[[16*x for x in b] for b in BL]
G = sp.Matrix([[sp.Rational(g[i].numerator, g[i].denominator) for g in gens] for i in range(4)])
H = hermite_normal_form(G); H = H[:, [j for j in range(H.shape[1]) if any(H[i, j] != 0 for i in range(4))]]
Lm = [[Fr(int(H[i, j])) for i in range(4)] for j in range(H.shape[1])]
BmLm = Mat(Lm)
assert all(inL(BmLm, sqm(b)) for b in Lm)
def trQa(beta, z): return beta.x*Qq(z)+beta.y*Bq(Jv(z), z)/(2*CC)
# even sublattice: L^{--} = {z in L^-: tr(sqrt3 Q_alpha(z)) in Z} (q mod 1 is additive on L^-)
qv = [trQa(r, z) for z in Lm]
assert all(v2(2*q) >= 0 for q in qv)
odd = [i for i, q in enumerate(qv) if v2(q) < 0]
if odd:
    i0 = odd[0]
    Lmm = [Lm[i0] if False else None]*0
    new_b = [[2*x for x in Lm[i0]]] + [[Lm[i][k]+(Lm[i0][k] if i in odd else 0) for k in range(4)] for i in range(4) if i != i0]
    Lm = new_b
assert all(v2(trQa(b_, z)) >= 0 for b_ in Ob for z in Lm)
BmLm = Mat(Lm)
assert all(inL(BmLm, sqm(b_)) for b_ in Lm), 'L-- not sqrt3-stable'
Gram = sp.Matrix([[sp.Rational(Bq(a_, b_).numerator, Bq(a_, b_).denominator) for b_ in Lm] for a_ in Lm])
Dual = BmLm*Gram.inv()
dual = [[Fr(int(sp.fraction(Dual[i, j])[0]), int(sp.fraction(Dual[i, j])[1])) for i in range(4)] for j in range(4)]
A_ = 6
def keyD(z):
    cc = coordsL(BmLm, z)
    return tuple(((x*2**A_).numerator*pow((x*2**A_).denominator, -1, 2**(A_+6))) % (2**A_) for x in cc)
seen = {}
ordr = [max(Fr(Dual[i, j]).denominator for i in range(4)) for j in range(4)]
for cc in itertools.product(*[range(int(sp.ilcm(*[sp.fraction(Gram.inv()[i, j])[1] for i in range(4)]))) for j in range(4)]):
    z = [sum(Fr(cc[j])*dual[j][i] for j in range(4)) for i in range(4)]
    k = keyD(z)
    if k not in seen: seen[k] = z
D = list(seen.values())
assert len(D) == abs(Gram.det()), (len(D), Gram.det())
idx = {keyD(z): i for i, z in enumerate(D)}; nD = len(D)
def frac2(q):
    q = Fr(q)
    if v2(q) >= 0: return Fr(0)
    k = -v2(q); n = q.numerator; d = q.denominator; d_odd = d >> k
    return Fr((n*pow(d_odd, -1, 2**k)) % (2**k), 2**k)
def e(q): return np.exp(2j*np.pi*float(frac2(q)))
lev = 0
while not all(v2((2**lev)*trQa(b, z)) >= 0 for b in Ob for z in D): lev += 1
lev += int(os.environ.get('EXTRA', '1'))
_MNC = {}
def Mn(beta):
    key = (beta.x, beta.y)
    if key not in _MNC: _MNC[key] = np.diag([e(trQa(beta, z)) for z in D])
    return _MNC[key]
_MMC = {}
def Mmu(a):
    key = (a.x, a.y)
    if key in _MMC: return _MMC[key]
    Mx = np.zeros((nD, nD))
    for z in D: Mx[idx[keyD(z)], idx[keyD(Oact_vec(a, z))]] = 1
    _MMC[key] = (chi(a) if CHIM else 1)*Mx
    return _MMC[key]
def Mw():
    Mx = np.zeros((nD, nD), dtype=complex)
    for i, x in enumerate(D):
        for j, y in enumerate(D): Mx[i, j] = e(SGN*Bq(x, y))
    return Mx/np.sqrt(nD)
def gmul(g, h):
    a, b, c, d = g; p, q, r_, s = h
    return (a*p+b*r_, a*q+b*s, c*p+d*r_, c*q+d*s)
MW = Mw(); MWi = np.linalg.inv(MW)
def Mnbar(y): return MWi@Mn(-y)@MW
def omega_lower(g):            # g with d a unit: g = n(b/d) m(1/d) nbar(c/d)
    a, b, c, d = g; di = d.inv()
    return Mn(b*di)@Mmu(di)@Mnbar(c*di)
def omega(g):
    a, b, c, d = g
    if isunit(d): return omega_lower(g)
    wg = (c, d, -a, -b)        # w g with w = [[0,1],[-1,0]]
    return MWi@omega_lower(wg)
def check_relations():
    bad = 0
    bad += not np.allclose(MW@MW, Mmu(K(-1)), atol=1e-8)
    for (a, b, c, d) in [(K(2), K(1), K(1), K(1)), (K(1, 1), K(1), K(1, -1)*0+K(1), None)][:1]:
        pass
    import random
    random.seed(3)
    O3 = elems_mod(3)
    tot = 0
    for _ in range(40):
        c = random.choice([u for u in O3 if isunit(u)]); d = random.choice([u for u in O3 if isunit(u)]); b = random.choice(O3)
        a = (K(1)+b*c)*d.inv()
        g = (a, b, c, d)
        wg = (c, d, -a, -b)
        if not isunit(wg[3]): continue
        tot += 1
        bad += not np.allclose(omega_lower(g), MWi@omega_lower(wg), atol=1e-8)
        h = (K(1), random.choice(O3), K(0), K(1)); gh = gmul(g, h)
        if isunit(gh[3]):
            tot += 1; bad += not np.allclose(omega(gh), omega(g)@omega(h), atol=1e-8)
    return bad, tot
_PHC = {}
def phi_vec(s, t):
    if (s, t) in _PHC: return _PHC[(s, t)]
    _PHC[(s, t)] = _phi_vec(s, t)
    return _PHC[(s, t)]
def _phi_vec(s, t):
    mu = [Fr(0), Fr(s, 4), Fr(t), Fr(0)]
    return np.array([1.0 if inL(BmL, [z[i]-mu[i] for i in range(4)]) else 0.0 for z in D])
zero_i = idx[keyD([Fr(0)]*4)]
def target(st, k): return (omega(k)@phi_vec(*st))[zero_i]
if __name__ == "__main__":
    print(PAIR, 'CHIM', CHIM, '|D|', nD, 'level', lev, 'relation failures/tests', check_relations())
