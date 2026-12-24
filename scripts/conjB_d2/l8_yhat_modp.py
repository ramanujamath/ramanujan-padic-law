"""T_1 and hat Y for L8 modulo p through the binomial form (prop:L8Yhatmodp).

mod p:  g(w) == (1/2) sum_{n=1}^{p-1} phi_n(w) 4^{-n} I_n(w),
 I_n(w) == ((w-h)_n/(1+w)_n) y^n sum_{j=0}^{p-1-n} (A+B(n+j+w)) (n-h+w)_j/j! y^j,  y = 16 z, h=(p-1)/2,
 phi_n(w) from (n+w)^2 phi_n = 16(n-1+w)^2 phi_{n-2} + (-4)^{n-1}(1+w)_{n-1}/(n-1)!.
Computed in F_p[w]/(w^2) and compared with T_1 mod p, hat Y mod p from the C-family recurrence.
"""
import sys
from fractions import Fraction as Fr
def primes(a, b):
    return [n for n in range(a, b) if all(n % d for d in range(2, int(n**.5)+1))]
class D:  # dual numbers mod p
    def __init__(s, a, b=0): s.a, s.b = a % P, b % P
    def __add__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a-o.a, s.b-o.b)
    def __rsub__(s, o): return D(o)-s
    def __rtruediv__(s, o): return D(o)/s
    def __mul__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a*o.a, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def inv(s): i = pow(s.a, -1, P); return D(i, -s.b*i*i)
    def __truediv__(s, o): o = o if isinstance(o, D) else D(o); return s*o.inv()
W = None
def md(x): x = Fr(x); return x.numerator*pow(x.denominator, -1, P) % P
def g_modp(A, B, z):
    h = (P-1)//2; y = md(16*z); Wd = D(0, 1)
    phi = {-1: D(0), 0: D(0)}; fac = D(1)  # (1+w)_{n-1}/(n-1)!
    for n in range(1, P):
        if n > 1: fac = fac*(Wd+(n-1))/(n-1)
        phi[n] = (16*(Wd+(n-1))*(Wd+(n-1))*phi[n-2] + pow(-4, n-1, P)*fac)/((Wd+n)*(Wd+n))
    tot = D(0)
    for n in range(1, P):
        pre = D(1)
        for i in range(n): pre = pre*(Wd+(i-h))/(Wd+(1+i))
        inner = D(0); term = D(1)
        for j in range(0, P-n):
            if j > 0: term = term*(Wd+(n-h+j-1))/j
            inner = inner + (Wd*B + (A+B*(n+j)))*term*pow(y, j, P)
        tot = tot + phi[n]*pow(pow(4, n, P), -1, P)*pre*pow(y, n, P)*inner
    return tot*pow(2, -1, P)
def g_direct(A, B, z):
    # sigma_k(w) mod (p,w^2) from the C-family recurrence, g = f/(1-2w)
    Wd = D(0, 1); zz = md(z)
    def Pc(m): return 2*(2*m-1)*(12*m*m-12*m+4)
    def Qc(m): return 128*(m-1)*(2*m-3)*(2*m-1)
    s_prev, s = D(0), (1-4*Wd*Wd)/((1+Wd)*(1+Wd)*(1+Wd))
    f = (Wd*B+(A+B))*zz*s
    for k in range(2, P):
        m = Wd+k
        s_prev, s = s, (Pc(m)*s - Qc(m)*s_prev)/(m*m*m)
        f = f + (Wd*B+(A+B*k))*pow(zz, k, P)*s
    return f/(1-2*Wd)
if __name__ == "__main__":
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    series = [(1, 6, Fr(1, 64)), (7, 30, Fr(-1, 128)), (11, 70, Fr(-1, 768)), (61, 462, Fr(1, 1600)), (2081, 24882, Fr(-1, 156800))]
    for A, B, z in series:
        bad = 0; cnt = 0
        for P in primes(11, PMAX):
            if any(f % P == 0 for f in (105, A, B, z.numerator, z.denominator)): continue
            globals()['P'] = P
            a, b = g_modp(A, B, z), g_direct(A, B, z); cnt += 1
            if (a.a, a.b) != (b.a, b.b): bad += 1
        print(f"z={z}: {cnt} primes, mismatches {bad}")
