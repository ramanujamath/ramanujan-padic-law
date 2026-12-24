"""Weil representations of SL_2(Z_2) on S(A_i), A_i = (L^-_i)'/L^-_i (i = 1, 2, the two places of F above 2),
exact in Q(zeta_P), and the targets lambda(Char(L_2+mu))(k1,k2) = (omega_1(k1) (x) omega_2(k2) Char(L_2+mu))(0)
for the (17,6,72) cycle at z=-1/39168.  PSI = +1 uses psi(x) = e(+frac_2 x), PSI = -1 its inverse."""
from lat2 import *
import os, random
PSI = int(os.environ.get('PSI', '1'))
def frac2(q):
    q = Fr(q)
    if v2(q) >= 0: return Fr(0)
    k = -v2(q); n = q.numerator; d = q.denominator; d_odd = d >> k
    return Fr((n*pow(d_odd, -1, 2**k)) % (2**k), 2**k)
def chiv(a):
    """chi_v = (., -6)_2 on Z_2^x: +1 iff a = +-1 mod 8."""
    a = Fr(a); assert v2(a) == 0
    r = (a.numerator*pow(a.denominator, -1, 8)) % 8
    return 1 if r in (1, 7) else -1
# ---------------- cyclotomic field Q(zeta_P), P = 2^E ----------------
E = 4; P = 2**E; NC = P//2
class Cy:
    __slots__ = ('c',)
    def __init__(s, c=None): s.c = c if c is not None else [Fr(0)]*NC
    @staticmethod
    def z(k, coef=1):
        k %= P; r = Cy()
        if k < NC: r.c[k] = Fr(coef)
        else: r.c[k-NC] = -Fr(coef)
        return r
    def __add__(s, o): return Cy([a+b for a, b in zip(s.c, o.c)])
    def __sub__(s, o): return Cy([a-b for a, b in zip(s.c, o.c)])
    def __mul__(s, o):
        if not isinstance(o, Cy): return Cy([a*Fr(o) for a in s.c])
        r = [Fr(0)]*(2*NC)
        for i, a in enumerate(s.c):
            if a == 0: continue
            for j, b in enumerate(o.c):
                if b: r[i+j] += a*b
        return Cy([r[i]-r[i+NC] for i in range(NC)])
    __rmul__ = __mul__
    def iszero(s): return all(a == 0 for a in s.c)
    def __eq__(s, o): return (s-o).iszero()
    def __repr__(s): return 'Cy(' + ','.join(str(a) for a in s.c) + ')'
ZERO = Cy(); ONE = Cy.z(0)
SQRT2 = Cy.z(P//8)+Cy.z(-P//8)            # zeta_8 + zeta_8^-1
def psi(q):
    f = frac2(q); assert (f*P).denominator == 1, q
    return Cy.z(PSI*int(f*P))
def matmul(A, B):
    n, m, l = len(A), len(B), len(B[0])
    return [[sum((A[i][k]*B[k][j] for k in range(m) if not A[i][k].iszero() and not B[k][j].iszero()), Cy()) for j in range(l)] for i in range(n)]
def eye(n): return [[ONE if i == j else Cy() for j in range(n)] for i in range(n)]
def mateq(A, B): return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A)))
# ---------------- the modules A_i ----------------
class Mod:
    def __init__(s, bs, G):
        s.bs, s.G = bs, G
        s.els = []
        for j, k in itertools.product(range(8), repeat=2):
            c = (Fr(j, 8), Fr(k, 8))
            if all(v2(G[r][0]*c[0]+G[r][1]*c[1]) >= 0 for r in range(2)): s.els.append(c)
        s.size = len(s.els); assert s.size == 2**v2(det2(G))
        s.idx = {s.key(c): i for i, c in enumerate(s.els)}
        s.Qv = [frac2((c[0]*c[0]*G[0][0]+2*c[0]*c[1]*G[0][1]+c[1]*c[1]*G[1][1])/2) for c in s.els]
        s.Bv = [[frac2(c[0]*d[0]*G[0][0]+(c[0]*d[1]+c[1]*d[0])*G[0][1]+c[1]*d[1]*G[1][1]) for d in s.els] for c in s.els]
        s.level = max(x.denominator for x in s.Qv)
    def key(s, c):
        return tuple((x - Fr(0)).__class__(x) for x in (frac2(c[0]) if v2(c[0]) < 0 else Fr(0), frac2(c[1]) if v2(c[1]) < 0 else Fr(0)))
    def fromvec(s, v):
        """class in A_i of the vector v of (L^-_i)' (2-adic vector in W_i)."""
        c = coords_in(v, s.bs)
        return s.idx[s.key(c)]
    # generators, as matrices M with (omega f)(x) = sum_y M[x][y] f(y)
    def n(s, b): return [[psi(Fr(b)*s.Qv[x]) if x == y else Cy() for y in range(s.size)] for x in range(s.size)]
    def m(s, a):
        a = Fr(a); M = [[Cy() for _ in range(s.size)] for _ in range(s.size)]
        for x, c in enumerate(s.els):
            y = s.idx[s.key((a*c[0], a*c[1]))]; M[x][y] = Cy.z(0, chiv(a))
        return M
    def wraw(s, sg): return [[psi(sg*s.Bv[x][y]) for y in range(s.size)] for x in range(s.size)]
A1 = Mod(L1, G1); A2 = Mod(L2, G2)
def fix_w(A):
    """omega(w) = gamma |A|^{-1/2} [psi(sg B(x,y))]; find (sg, gamma in mu_8) with omega(w)^2 = omega(m(-1))
    and (omega(w) omega(n(1)))^3 = 1, as forced for a representation of SL_2(Z_2)."""
    sols = []
    nrm = Cy.z(0, Fr(1, 2)) if A.size == 4 else (Cy.z(0, Fr(1, 4))*SQRT2 if A.size == 8 else None)   # |A|^{-1/2}
    assert A.size == 8
    for sg in (1, -1):
        W0 = [[nrm*e for e in row] for row in A.wraw(sg)]
        for g in range(8):
            W = [[Cy.z(g*P//8)*e for e in row] for row in W0]
            if not mateq(matmul(W, W), A.m(-1)): continue
            X = matmul(W, A.n(1))
            if mateq(matmul(matmul(X, X), X), eye(A.size)): sols.append((sg, g, W))
    return sols
def mod2e(q, e): q = Fr(q); return (q.numerator*pow(q.denominator, -1, 2**e)) % 2**e
class Rep:
    def __init__(s, A, W): s.A, s.W = A, W; s.cache = {}
    def omega(s, k, e=6):
        """omega(k) for k = (a b; c d) in SL_2(Z_2) (entries rational 2-adic integers), via
        k = n(b/d) m(1/d) nbar(c/d) (d unit), nbar(z) = w^-1 n(-z) w;  k = n(a/c) w m(-c) n(d/c) (c unit)."""
        a, b, c, d = [Fr(x) for x in k]
        key = tuple(mod2e(x, e) for x in (a, b, c, d))
        if key in s.cache: return s.cache[key]
        A = s.A; W = s.W; Winv = matmul(matmul(W, W), matmul(W, W)); Winv = matmul(Winv, matmul(W, W)) if False else matmul(A.m(-1), W)
        if v2(d) == 0:
            nb = matmul(matmul(Winv, A.n(-c/d)), W)
            M = matmul(matmul(A.n(b/d), A.m(1/d)), nb)
        else:
            assert v2(c) == 0
            M = matmul(matmul(matmul(A.n(a/c), W), A.m(-c)), A.n(d/c))
        s.cache[key] = M
        return M
def kmul(k, l):
    a, b, c, d = k; e_, f, g, h = l
    return (a*e_+b*g, a*f+b*h, c*e_+d*g, c*f+d*h)
def randk(rng, e=6):
    while True:
        a, b, c = [Fr(rng.randrange(2**e)) for _ in range(3)]
        if v2(a) == 0:
            d = (1+b*c)/a
            return (a, b, c, d)
if __name__ == '__main__':
    for nm, A in (('A1', A1), ('A2', A2)):
        print(nm, '|A| =', A.size, ' level =', A.level, ' Q values:', sorted(set(A.Qv)))
        sols = fix_w(A)
        print('  solutions (sign of B, gamma = zeta_8^g):', [(s_[0], s_[1]) for s_ in sols])
