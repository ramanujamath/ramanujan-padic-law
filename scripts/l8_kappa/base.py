"""Local matching at p=2 for the L8 cycles (D_tau,-32) = (-32m,-32), m = 5 (z=1/160) or 29 (z=1/156832).
Generalizes scripts/kappa_p2/p2base.py, p2t.py (level 6, prop:kappa2) to the level-8 lattice
L = {(a b; 8c d)}, Q = det, with tau_z = i sqrt(m/8) (form [8,0,m]) and u_- (form [8,-8,3]).
F = Q(sqrt m), F_2 = Q_4; E = F(sqrt-2) is ramified over F at 2, so chi_v is ramified (conductor 8)."""
from fractions import Fraction as Fr
import itertools, os
M = int(os.environ.get('MM', '5'))
assert M % 8 == 5                      # F_2 = Q_4 (unramified), d^{-1} = O locally
def v2(q):
    q = Fr(q)
    if q == 0: return 99
    n, d = q.numerator, q.denominator; v = 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v
class K:
    __slots__ = ('x', 'y')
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
    def inv(s): n = s.N(); return K(s.x/n, -s.y/n)
    def __eq__(s, o): o = o if isinstance(o, K) else K(o); return s.x == o.x and s.y == o.y
    def __hash__(s): return hash((s.x, s.y))
    def __repr__(s): return f"({s.x}+{s.y}r)"
Ob = (K(1), K(Fr(1, 2), Fr(1, 2)))     # Z_2-basis of O_{F_2}; d^{-1} = O at 2
def coords(z, b=Ob):
    (a0, a1), (b0, b1) = (b[0].x, b[0].y), (b[1].x, b[1].y)
    det = a0*b1-a1*b0
    return (z.x*b1-z.y*b0)/det, (a0*z.y-a1*z.x)/det
def res(q, mod):
    q = Fr(q); assert v2(q) >= 0
    return (q.numerator*pow(q.denominator, -1, mod)) % mod
def cls(z, e, b=Ob): return tuple(res(c, 2**e) for c in coords(z, b))
def fromcls(t, b=Ob): return t[0]*b[0]+t[1]*b[1]
def elems_mod(n): return [fromcls((i, j)) for i in range(2**n) for j in range(2**n)]
def isunit(z): return v2(z.N()) == 0
def chi2(x):
    """(x,-2)_2 for a 2-adic unit x (rational): +1 iff x = 1,3 mod 8 (norms from Q_2(sqrt-2))."""
    return 1 if res(x, 8) in (1, 3) else -1
def chiv(a):
    """chi_v = chi_{E/F} on units of F_2 = Q_4: (N a, -2)_2."""
    return chi2(a.N())
def F1_classes(n):
    """F^1 = {u/u'} modulo 1+2^n O, with rho(u/u') = chi_v(u); checks rho is well defined."""
    img = {}
    for u in elems_mod(n+3):
        if not isunit(u): continue
        h = u*u.conj().inv(); key = cls(h, n); r = chiv(u)
        if key in img and img[key][1] != r: raise Exception('rho not well defined mod 2^%d' % n)
        img.setdefault(key, (h, r))
    return img
