# Minimal p-adic arithmetic with valuation tracking: x = p^v * u, u a unit mod p^K.
from fractions import Fraction as Fr
class P:
    __slots__ = ('v', 'u', 'p', 'K')
    def __init__(s, p, K, v, u):
        s.p, s.K = p, K
        m = p**K
        u %= m
        if u == 0: s.v, s.u = 10**9, 0; return
        while u % p == 0: u //= p; v += 1
        s.v, s.u = v, u % m
    @staticmethod
    def of(p, K, x):
        x = Fr(x)
        if x == 0: return P(p, K, 10**9, 0)
        n, d = x.numerator, x.denominator; v = 0
        while n % p == 0: n //= p; v += 1
        while d % p == 0: d //= p; v -= 1
        return P(p, K, v, n*pow(d, -1, p**K))
    def __mul__(s, o):
        if not isinstance(o, P): o = P.of(s.p, s.K, o)
        if s.u == 0 or o.u == 0: return P(s.p, s.K, 10**9, 0)
        return P(s.p, s.K, s.v+o.v, s.u*o.u)
    __rmul__ = __mul__
    def inv(s): return P(s.p, s.K, -s.v, pow(s.u, -1, s.p**s.K))
    def __truediv__(s, o):
        if not isinstance(o, P): o = P.of(s.p, s.K, o)
        return s*o.inv()
    def __rtruediv__(s, o): return P.of(s.p, s.K, o)*s.inv()
    def __add__(s, o):
        if not isinstance(o, P): o = P.of(s.p, s.K, o)
        if s.u == 0: return o
        if o.u == 0: return s
        v = min(s.v, o.v); p, K = s.p, s.K
        # precision: relative K digits from the smaller valuation
        a = s.u*p**(s.v-v) if s.v-v < K else 0
        b = o.u*p**(o.v-v) if o.v-v < K else 0
        return P(p, K, v, a+b)
    __radd__ = __add__
    def __neg__(s): return P(s.p, s.K, s.v, -s.u)
    def __sub__(s, o): return s+(-o if isinstance(o, P) else P.of(s.p, s.K, -Fr(o)))
    def __rsub__(s, o): return P.of(s.p, s.K, o)+(-s)
    def __pow__(s, n):
        if n < 0: return s.inv()**(-n)
        return P(s.p, s.K, s.v*n, pow(s.u, n, s.p**s.K))
    def mod(s, e):
        """integer representative mod p^e (requires v>=0)"""
        if s.u == 0 or s.v >= e: return 0
        assert s.v >= 0, ('non-integral', s.v)
        return s.u*s.p**s.v % s.p**e
