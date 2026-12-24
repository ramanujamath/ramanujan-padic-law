"""Local data at p=2 for the (17,6,72) cycle z=-1/39168: level-6 lattice L={(a b;6c d)}, Q=det,
tau'_z with form [6,-12,23] (D'=-408), u_+ = sqrt(-6)/6 (form [6,0,1], D=-24).
F = Q(sqrt17); 2 splits in F: F_2 = Q_2 x Q_2 via sqrt17 -> (s,-s), s^2=17, s = 1 mod 8.
sqrt17 acts on L (x) Q by T = J/24, J(z) = s1 z s2.  We compute the largest O_F-stable sublattice L^-
of L_2, its two components L^-_i = e_i L^- in the eigenspaces W_i (T = +-s), their discriminant
modules A_i = (L^-_i)'/L^-_i with the Q_2/Z_2-valued form Q, and Char(L_2+mu) on A_1 (+) A_2.
2-adic numbers are represented by rationals with s replaced by s_N, s_N^2 = 17 mod 2^N (N=PREC);
every result is reduced modulo 2^e with e << N and checked to be independent of N."""
from fractions import Fraction as Fr
import itertools, os
PREC = int(os.environ.get('PREC', '80'))
def v2(q):
    q = Fr(q)
    if q == 0: return 10**9
    n, d = q.numerator, q.denominator; v = 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v
def sqrt17(N):
    s = 1
    for k in range(3, N+3):                     # s^2 = 17 mod 2^k -> mod 2^(k+1)
        if (s*s-17) % 2**(k+1): s += 2**(k-1)
    s %= 2**(N+1)
    if s % 8 != 1: s = (-s) % 2**(N+1)
    assert (s*s-17) % 2**N == 0 and s % 8 == 1
    return s
S = sqrt17(PREC)
def mm(a, b): return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def det2(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
s1 = [[Fr(-12), Fr(46)], [Fr(-12), Fr(12)]]   # [6,-12,23]: s1^2 = -408
s2 = [[Fr(0), Fr(2)], [Fr(-12), Fr(0)]]       # [6,0,1]:    s2^2 = -24
assert mm(s1, s1) == [[-408, 0], [0, -408]] and mm(s2, s2) == [[-24, 0], [0, -24]]
def tom(v): return [[v[0], v[1]], [v[2], v[3]]]
def tov(m): return [m[0][0], m[0][1], m[1][0], m[1][1]]
def T(v): return [x/24 for x in tov(mm(mm(s1, tom(v)), s2))]
def Q(v): return det2(tom(v))
def B(x, y): return Q([x[i]+y[i] for i in range(4)])-Q(x)-Q(y)
_t = [Fr(1), Fr(2), Fr(3), Fr(5)]
assert T(T(_t)) == [17*x for x in _t]
assert all(B(T([Fr(int(i == j)) for j in range(4)]), [Fr(int(k == j)) for j in range(4)]) ==
           B([Fr(int(i == j)) for j in range(4)], T([Fr(int(k == j)) for j in range(4)])) for i in range(4) for k in range(4))
BL = [[Fr(1), 0, 0, 0], [0, Fr(1), 0, 0], [0, 0, Fr(6), 0], [0, 0, 0, Fr(1)]]
BL = [[Fr(x) for x in b] for b in BL]
def coordsL(v): return [v[0], v[1], v[2]/6, v[3]]
def inL2(v): return all(v2(c) >= 0 for c in coordsL(v))
def e1(v): tv = T(v); return [(v[i]+tv[i]/S)/2 for i in range(4)]
def e2(v): tv = T(v); return [(v[i]-tv[i]/S)/2 for i in range(4)]
def comb(c, bs): return [sum(Fr(c[j])*bs[j][i] for j in range(len(bs))) for i in range(4)]
# L^- = {z in L : e1 z in L_2}; it contains 2^K L for K large: find K and the subgroup of L/2^K L
KK = int(os.environ.get('KK', '3'))
sub = [c for c in itertools.product(range(2**KK), repeat=4) if inL2(e1(comb(c, BL)))]
indexLm = 16**KK // len(sub)
# Z_2-basis of L^- by Hermite normal form of the generators
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
G = sp.Matrix([list(c) for c in sub] + [[2**KK*int(i == j) for j in range(4)] for i in range(4)]).T
H = hermite_normal_form(G)
H = H[:, [j for j in range(H.shape[1]) if any(H[i, j] != 0 for i in range(4))]]
Lm = [comb([int(H[i, j]) for i in range(4)], BL) for j in range(H.shape[1])]
assert len(Lm) == 4 and all(inL2(e1(b)) for b in Lm)
# components: L^-_i = e_i L^-, rank 2 each; choose Z_2-bases
def rank2basis(vs):
    """Z_2-basis of the Z_2-span of 2-adic vectors vs in a 2-dim space (by 2-adic elimination on two coordinates)."""
    vs = [list(v) for v in vs]
    # pick two coordinates on which the projection is injective
    for (p, q) in itertools.combinations(range(4), 2):
        M = sp.Matrix([[v[p], v[q]] for v in vs])
        if M.rank() == 2: break
    # 2-adic Hermite: work with the 2x? matrix of (p,q)-coordinates, column ops over Z_(2)
    cols = [(v[p], v[q], v) for v in vs]
    basis = []
    for coord in (0, 1):
        cand = [c for c in cols if c[coord] != 0]
        piv = min(cand, key=lambda c: v2(c[coord]))
        basis.append(piv[2])
        new = []
        for c in cols:
            if c is piv: continue
            f = c[coord]/piv[coord]          # 2-adic integer since piv has minimal valuation
            nv = [c[2][i]-f*piv[2][i] for i in range(4)]
            new.append((nv[p], nv[q], nv))
        cols = [c for c in new if c[0] != 0 or c[1] != 0]
        if coord == 0:
            cols = [c for c in cols]
    return basis
L1 = rank2basis([e1(b) for b in Lm]); L2 = rank2basis([e2(b) for b in Lm])
def gram(bs): return [[B(x, y) for y in bs] for x in bs]
G1, G2 = gram(L1), gram(L2)
def coords_in(v, bs):
    """coordinates of v in the 2-adic basis bs of its 2-dim space (least squares on two coordinates)."""
    for (p, q) in itertools.combinations(range(4), 2):
        a, b, c, d = bs[0][p], bs[1][p], bs[0][q], bs[1][q]
        dt = a*d-b*c
        if dt != 0 and v2(dt) == min(v2(a*dt/dt*d-b*c) for _ in [0]):
            pass
        if dt != 0:
            x = (v[p]*d-b*v[q])/dt; y = (a*v[q]-c*v[p])/dt
            res = [v[i]-x*bs[0][i]-y*bs[1][i] for i in range(4)]
            if all(v2(r) >= PREC-20 for r in res): return [x, y]
    raise Exception('not in span')
if __name__ == '__main__':
    print('PREC', PREC, 's mod 2^20 =', S % 2**20)
    print('[L_2 : L^-] =', indexLm)
    print('v2 Gram L^-_1:', [[v2(x) for x in r] for r in G1], ' det v2:', v2(det2(G1)))
    print('v2 Gram L^-_2:', [[v2(x) for x in r] for r in G2], ' det v2:', v2(det2(G2)))
