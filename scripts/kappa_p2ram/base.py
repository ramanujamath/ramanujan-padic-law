"""Local matching at p=2 with a RAMIFIED character, for the log 2 value (prop:L8kappa2).
F = Q(sqrt3), E = F(sqrt-2), chi_v(a) = (N_{F/Q} a, -2)_{Q_2}; rho_2(h) = chi_v(a) for h = a/a'.
Adapted from scripts/kappa_p2 (which treats unramified chi_v only)."""
from fractions import Fraction as Fr
import itertools, os
M = 3
def v2(q):
    q = Fr(q)
    if q == 0: return 99
    n, d = q.numerator, q.denominator; v = 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v
class K:
    def __init__(s, x, y=0): s.x = Fr(x); s.y = Fr(y)
    def __add__(s, o): o = o if isinstance(o, K) else K(o); return K(s.x+o.x, s.y+o.y)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, K) else K(o); return K(s.x-o.x, s.y-o.y)
    def __rsub__(s, o): return K(o)-s
    def __neg__(s): return K(-s.x, -s.y)
    def __mul__(s, o): o = o if isinstance(o, K) else K(o); return K(s.x*o.x+M*s.y*o.y, s.x*o.y+s.y*o.x)
    __rmul__ = __mul__
    def conj(s): return K(s.x, -s.y)
    def N(s): return s.x*s.x-M*s.y*s.y
    def tr(s): return 2*s.x
    def inv(s): n = s.N(); return K(s.x/n, -s.y/n)
    def __eq__(s, o): o = o if isinstance(o, K) else K(o); return s.x == o.x and s.y == o.y
    def __hash__(s): return hash((s.x, s.y))
    def __repr__(s): return f"({s.x}+{s.y}r)"
r = K(0, 1)
Ob = (K(1), r)                         # O_F = Z[sqrt3]
Db = (K(Fr(1, 2)), K(0, Fr(1, 6)))     # d^{-1} = (1/(2 sqrt3)) O
def coords(z, b):
    (a0, a1), (b0, b1) = (b[0].x, b[0].y), (b[1].x, b[1].y)
    det = a0*b1-a1*b0
    return (z.x*b1-z.y*b0)/det, (a0*z.y-a1*z.x)/det
def res(q, mod):
    q = Fr(q); assert v2(q) >= 0
    return (q.numerator*pow(q.denominator, -1, mod)) % mod
def cls(z, b, e): return tuple(res(c, 2**e) for c in coords(z, b))
def fromcls(t, b): return t[0]*b[0]+t[1]*b[1]
def elems_mod(n, b=Ob): return [fromcls((i, j), b) for i in range(2**n) for j in range(2**n)]
def isunit(z): return v2(z.N()) == 0
# Hilbert symbol (x,-2)_2 for x in Q_2^x
def hilb_m2(x):
    x = Fr(x); k = v2(x); u = x/2**k
    u8 = res(u, 8)
    eps = ((u8-1)//2) % 2; om = ((u8*u8-1)//8) % 2
    return -1 if (eps+om) % 2 else 1
def chi(a): return hilb_m2(a.N())                     # chi_v on F_2^x
def rho(h):                                           # h in F^1
    if h == K(-1): return chi(r)
    return hilb_m2(2+h.tr())
