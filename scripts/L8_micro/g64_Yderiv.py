# (G64) Y_p round 9 (2026-12-30): the deformation in h.  With h = (eps-1)/2 and integer ranges U = floor(h_p/2), K_B = floor((h_p-1)/2),
#   Y_p = (p-1) 2^{1-p} 3^{h_p} D_p(p)  exactly, D_p(eps) the dual double sum of rem:L8Ypdual with h kept as a variable,
# so Y_p == -(3/p)(1 - p - p q_p(2) + (p/2) q_p(3)) (D_p(0) + p D_p'(0)) (mod p^2).  Checks:
#  (1) the congruence above;  (2) D_p(0) == (3/p) q_p(2)/2 (mod p);
#  (3) with D_p(0) = (3/p) qt2/2 + p d_0 (mod p^2): (3/p)(d_0 + D_p'(0)) == q2/2 + q2^2/8 - q2 q3/4 + [p==3 mod 4] G/32 (mod p)
#      [this is the Y_p law, i.e. (G64), rewritten]   all at 11 <= p < PMAX.
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange
from g64_gamma_split import red, pieces, gam
class D:
    __slots__=('a','b')
    def __init__(s,a,b=0): s.a=Fr(a); s.b=Fr(b)
    def __add__(s,o): o=o if isinstance(o,D) else D(o); return D(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,D) else D(o); return D(s.a-o.a,s.b-o.b)
    def __rsub__(s,o): return D(o)-s
    def __neg__(s): return D(-s.a,-s.b)
    def __mul__(s,o): o=o if isinstance(o,D) else D(o); return D(s.a*o.a,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s): return D(1/s.a,-s.b/(s.a*s.a))
    def __truediv__(s,o): o=o if isinstance(o,D) else D(o); return s*o.inv()
    def __rtruediv__(s,o): return D(o)*s.inv()
def q(x):
    y=2*x+1
    return 9*y*y*y/(4*(x+1)*(x+2)*(2*x+3))
def Dsum(p):
    hp=(p-1)//2; U=hp//2; KB=(hp-1)//2
    h=D(Fr(-1,2),Fr(1,2))   # h = (eps-1)/2
    tot=D(0)
    # A part: t=h-2u, u=1..U; c-part: C(h-1,2u-1) 9^{-u}/(2t+1)^3 ; tail sum_{v=0}^{u-1}(4s+1)W_s/W_t, s=h-2v
    for u in range(1,U+1):
        t=h-2*u
        C=D(1)
        for i in range(2*u-1): C=C*(h-1-i)
        C=C/factorial(2*u-1)
        cp=C*Fr(1,9**u)/((2*t+1)*(2*t+1)*(2*t+1))
        # W_{t+2}/W_t ... accumulate
        tail=D(0); ratio=D(1); x=t
        # s from t+2 up to h: s=t+2i, i=1..u
        for i in range(1,u+1):
            ratio=ratio*q(x); x=x+2
            s=t+2*i
            tail=tail+(4*s+1)*ratio
        tot=tot+cp*tail
    # B part: t=h-1-2v, v=0..KB; c-part C(h-1,2v) 3^{-1}9^{-v}/(2t+1)^3; head = sum_{k=v}^{KB} (4s+1)W_s/W_t, s=h-1-2k
    for v in range(0,KB+1):
        t=h-1-2*v
        C=D(1)
        for i in range(2*v): C=C*(h-1-i)
        C=C/factorial(2*v)
        cp=C*Fr(1,3*9**v)/((2*t+1)*(2*t+1)*(2*t+1))
        head=D(0); ratio=D(1)  # W_s/W_t for s=t-2w
        s=t; head=head+(4*s+1)*ratio
        for w in range(1,KB-v+1):
            x=t-2*w
            ratio=ratio/q(x)
            s=t-2*w
            head=head+(4*s+1)*ratio
        tot=tot-cp*head
    return tot

if __name__ == '__main__':
    from sympy import legendre_symbol as ls
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    n = c1 = c2 = c3 = 0
    for p in primerange(11, PMAX):
        Dv = Dsum(p); P2 = p*p; hp = (p-1)//2; n += 1
        pref = Fr(p-1, 2**(p-1))*3**hp
        _, _, _, _, Y, _ = pieces(p)
        c1 += (red(pref, P2)*(red(Dv.a, P2)+p*red(Dv.b, p))) % P2 == red(Y, P2)
        e = int(ls(3, p)); q2 = ((pow(2, p-1, P2)-1)//p) % p; q3 = ((pow(3, p-1, P2)-1)//p) % p; qt2 = ((pow(2, p-1, p**3)-1)//p) % P2
        a = red(Dv.a, P2); c2 += a % p == e*q2*pow(2, -1, p) % p
        r = (a - e*qt2*pow(2, -1, P2)) % P2; d0 = (r//p) % p
        G = pow(gam(1, 4, p), 4, p); dl = 0 if p % 4 == 1 else 1
        c3 += (d0+red(Dv.b, p))*e % p == (q2*pow(2, -1, p)+q2*q2*pow(8, -1, p)-q2*q3*pow(4, -1, p)+dl*G*pow(32, -1, p)) % p
        print(p, flush=True) if p % 100 < 4 else None
    print(f'(1) Y_p == prefactor (D(0)+pD\'(0)) mod p^2: {c1}/{n};  (2) D(0) == (3/p)q2/2 mod p: {c2}/{n};  (3) rewritten Y_p law: {c3}/{n}   (11<=p<{PMAX})')
