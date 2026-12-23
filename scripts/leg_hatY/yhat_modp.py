"""hat Y modulo p from the deformed Pfaff form, in F_p[eps]/(eps^2); compare with the direct definition."""
import sys
from fractions import Fraction as Fr
from math import comb

SER = [('Leg32', Fr(1,2), 16, (32,12,256), Fr(1,576), 1, 8),
       ('Leg54', Fr(1,3), 27, (54,21,729), Fr(1,300), 1, 32),
       ('Leg54', Fr(1,3), 27, (54,21,729), Fr(-1,1350), 13, 81),
       ('Leg54', Fr(1,3), 27, (54,21,729), Fr(1,8748), 17, 160),
       ('Leg54', Fr(1,3), 27, (54,21,729), Fr(1,326700), 1427, 18144)]

def md(x, M):
    x = Fr(x); return x.numerator * pow(x.denominator, -1, M) % M

class D:  # dual numbers mod p
    p = None
    def __init__(s, a, b=0): s.a = a % D.p; s.b = b % D.p
    def __add__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a-o.a, s.b-o.b)
    def __mul__(s, o): o = o if isinstance(o, D) else D(o); return D(s.a*o.a, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def inv(s): ia = pow(s.a, -1, D.p); return D(ia, -s.b*ia*ia)
    def __truediv__(s, o): o = o if isinstance(o, D) else D(o); return s*o.inv()

def yhat_pfaff(ser, p):
    fam, a, R, abc, z, A, B = ser
    D.p = p
    am = md(a, p); m = (-am) % p; mp = p-1-m; h = (p-1)//2
    w = D(0, 1)
    t = md(4*R*z, p)
    def mu0(n): # (a)_n/n! mod p, n<=m
        v = 1
        for i in range(n): v = v*(am+i) % p*pow(i+1, -1, p) % p
        return v
    mu = [mu0(n) if n <= m else 0 for n in range(p)]
    nu = [((-1)**n*comb(mp, n)) % p if n <= mp else 0 for n in range(p)]
    # psi_j(w)
    psi = [D(0)]
    for j in range(1, p):
        s = D(0)
        rng = range(1, j+1) if j <= m else [m+1]
        for i in rng:
            term = D(mu[i-1]) / ((D(i)+w)*(D(i)+w))
            for l in range(i, j):
                f = (D(am+l)+w)/(D(1+l)+w); term = term*f*f
            s = s + term
        psi.append(s)
    g = D(0)
    half = md(Fr(1,2), p)
    for k in range(1, p):
        if k <= h:
            C = D(1)
            for l in range(k): C = C*(D(half+l)+w)/(D(1+l)+w)
        else:
            Rk = D(1)
            for l in range(k):
                if l != h: Rk = Rk*D(half+l)
                Rk = Rk/(D(1+l))
            C = D(0, Rk.a)
        N = D(0)
        for j in range(1, k+1):
            N = N + D(nu[k-j])*psi[j]
        g = g + (D(A+B*k)+B*w)*D(pow(t, k, p))*C*N
    g = g*D(md(Fr(1, 2*R), p))
    return g.a, g.b

def yhat_direct(ser, p):
    fam, a, R, abc, z, A, B = ser
    a0, b, c = abc
    K = 6; M = p**K
    P = lambda n: 2*(2*n-1)*(a0*n*n-a0*n+b); Q = lambda n: 4*c*(n-1)*(2*n-1)*(2*n-3)
    zz = md(z, M)
    s = [0, 1]
    for n in range(2, p):
        s.append((P(n)*s[-1]-Q(n)*s[-2])*pow(n**3, -1, M) % M)
    T1 = sum((A+B*k)*s[k]*pow(zz, k, M) for k in range(p)) % M
    sg = [1, 0]
    for k in range(1, p):
        n = k+p
        sg.append((P(n)*sg[-1]-Q(n)*sg[-2])*pow(n**3, -1, M) % M)
    Ss = sum((A+B*(p+n))*sg[n+1]*pow(zz, n, M) for n in range(p)) % M
    num = (-comb(2*p-2, p-1)*Ss) % M
    TY = (num//(p*p))*pow(4*c, -1, p**3) % p**2
    d = (TY-T1) % p**2
    return T1 % p, (d//p) % p

if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    for ser in SER:
        ok = 0; n = 0
        for p in range(13, PMAX):
            if any(p % q == 0 for q in range(2, int(p**.5)+1)): continue
            z = ser[4]
            if any(x % p == 0 for x in (z.numerator, z.denominator, (1-4*ser[2]*z).numerator, ser[5], ser[6])): continue
            n += 1
            ok += yhat_pfaff(ser, p) == yhat_direct(ser, p)
        print(ser[0], ser[4], ok, '/', n)
