# Checks for lem:legepw and thm:legYred (the Y law for Leg32/Leg54 reduced to one value at tau_z).
#  (a) deformed truncation error, L8 normalization sigma_1 = (1-4w^2)/(1+w)^3:
#      e(0) == chi p (mod p^2), e'(0) == 2 chi, e1(0) == 0 (mod p^2), e1'(0) == 0 (mod p);
#  (b) W_{p-1}(0)/p^2 == 1/(12c) (mod p) for the Casoratian;
#  (c) the Wronskian identity theta_q^3(2 s'_p/F) = 2 h E'_p - C Phi exactly as power series in x (p = 5, 7, 11).
import sys
from fractions import Fraction as Fr
import sympy as sp
from sympy import primerange, kronecker_symbol as kr

FAM = {'Leg32': ((32, 12, 256), 64, -4), 'Leg54': ((54, 21, 729), 108, -3)}

class Dual:
    def __init__(s, a, b=Fr(0)): s.a = Fr(a); s.b = Fr(b)
    def _c(s, o): return o if isinstance(o, Dual) else Dual(o)
    def __add__(s, o): o = s._c(o); return Dual(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o): o = s._c(o); return Dual(s.a-o.a, s.b-o.b)
    def __rsub__(s, o): return Dual(o)-s
    def __mul__(s, o): o = s._c(o); return Dual(s.a*o.a, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def __truediv__(s, o): o = s._c(o); return Dual(s.a/o.a, (s.b*o.a-s.a*o.b)/o.a**2)
    def __pow__(s, k):
        r = Dual(1)
        for _ in range(k): r = r*s
        return r

def red(x, m): return x.numerator*pow(x.denominator, -1, m) % m

def PQ(fam):
    a0, b, c = FAM[fam][0]
    return (lambda n: 2*(2*n-1)*(a0*n*n-a0*n+b)), (lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)), c

def sigma(fam, p):
    P, Q, c = PQ(fam); w = Dual(0, 1)
    sg = [Dual(0), (1-4*w*w)/(1+w)**3]
    for k in range(2, p):
        n = k+w; sg.append((P(n)*sg[-1]-Q(n)*sg[-2])/n**3)
    return sg, P, Q, c, w

def check_ab(fam, p):
    sg, P, Q, c, w = sigma(fam, p); chi = kr(FAM[fam][2], p) % p
    e = P(p+w)*sg[p-1]-Q(p+w)*sg[p-2]; e1 = Q(p+1+w)*sg[p-1]
    W = Fr(1)
    for k in range(2, p): W *= Fr(Q(k), k**3)
    return (red(e.a, p*p) == chi*p % (p*p), red(e.b, p) == 2*chi % p, red(e1.a, p*p) == 0, red(e1.b, p) == 0,
            red(W/(p*p), p) == pow(12*c, -1, p))

def check_c(fam, p):
    x = sp.symbols('x'); N = 2*p+4
    sg, P, Q, c, w = sigma(fam, p); lam = FAM[fam][1]
    r = [Fr(1)]
    for k in range(1, N+1): r.append((P(k)*r[-1]-Q(k)*(r[-2] if k >= 2 else 0))/k**3)
    F = sum(sp.Rational(r[k])*x**k for k in range(N+1))
    s0 = sum(sp.Rational(sg[k].a)*x**k for k in range(p)); sd = sum(sp.Rational(sg[k].b)*x**k for k in range(p))
    e = P(p+w)*sg[p-1]-Q(p+w)*sg[p-2]; e1 = Q(p+1+w)*sg[p-1]
    Ed = -sp.Rational(e.b)*x**p+sp.Rational(e1.b)*x**(p+1)
    s = 1-lam*x; h = F**2*s; phi = F*s
    tx = lambda g: sp.expand(x*sp.diff(g, x)); ser = lambda g: sp.series(g, x, 0, N+1).removeO()
    tq = lambda g: ser(phi*tx(g))
    Phi = ser(2*s0/F)
    lhs = tq(tq(tq(ser(2*sd/F))))
    C = 3*phi*tq(tq(Phi))+3*tq(phi)*tq(Phi)+tq(tq(phi))*Phi
    d = sp.expand(lhs-ser(2*h*Ed-C))
    return all(d.coeff(x, k) == 0 for k in range(N+1))

if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    for fam in FAM:
        P_ = [p for p in primerange(7, PMAX)]
        R = [check_ab(fam, p) for p in P_]
        names = ['e(0)==chi p', "e'(0)==2chi", 'e1(0)==0', "e1'(0)==0", 'W_{p-1}/p^2==1/(12c)']
        print(fam, ', '.join(f'{n}: {sum(r[i] for r in R)}/{len(P_)}' for i, n in enumerate(names)), f'(7<=p<{PMAX})')
        print(fam, 'Wronskian identity exact, p=5,7,11:', [check_c(fam, p) for p in (5, 7, 11)])
