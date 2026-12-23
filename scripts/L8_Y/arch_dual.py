"""Archimedean deformed companion law, derivative computed exactly by dual numbers.
Y_inf = d/dw|_0 sum_n (A+B(n+w))(sigma_n(w)-kappa(w) r_n(w)) z^n."""
import mpmath as mp, sys
from fractions import Fraction as Fr
SER = {'1/64': (1, 6, Fr(1, 64)), '1/1600': (61, 462, Fr(1, 1600)), '-1/128': (7, 30, Fr(-1, 128)),
       '-1/768': (11, 70, Fr(-1, 768)), '-1/156800': (2081, 24882, Fr(-1, 156800))}
def Pd(k):  # P(k+w) as (val, der)
    return (2*(2*k-1)*(12*k*k-12*k+4), 4*(12*k*k-12*k+4)+2*(2*k-1)*(24*k-12))
def Qd(k):
    return (128*(k-1)*(2*k-3)*(2*k-1), 128*((2*k-3)*(2*k-1)+2*(k-1)*(2*k-1)+2*(k-1)*(2*k-3)))
def mul(a, b): return (a[0]*b[0], a[0]*b[1]+a[1]*b[0])
def inv(a): return (1/a[0], -a[1]/a[0]**2)
def sub(a, b): return (a[0]-b[0], a[1]-b[1])
def Yinf(A, B, z, N=None):
    N = N or int(mp.mp.dps*3.6)+40
    zz = mp.mpf(z.numerator)/z.denominator
    r = [(mp.mpf(1), mp.mpf(0))]; s = [(mp.mpf(0), mp.mpf(0)), (mp.mpf(1), mp.mpf(-3))]
    r.append(mul(Pd(1), inv((mp.mpf(1), mp.mpf(3)))))
    for k in range(2, N):
        n3 = (mp.mpf(k)**3, 3*mp.mpf(k)**2); i3 = inv(n3)
        P = Pd(k); Q = Qd(k)
        r.append(mul(i3, sub(mul(P, r[-1]), mul(Q, r[-2]))))
        s.append(mul(i3, sub(mul(P, s[-1]), mul(Q, s[-2]))))
    kap = mul(s[-1], inv(r[-1]))
    f0 = 0; f1 = 0
    for n in range(N):
        d = sub(s[n], mul(kap, r[n])); c = (A+B*n, B)
        t = mul(c, d); f0 += t[0]*zz**n; f1 += t[1]*zz**n
    return f0, f1, kap
if __name__ == '__main__':
    mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 80
    A, B, z = SER[sys.argv[1]]
    f0, f1, kap = Yinf(A, B, z)
    print(mp.nstr(f0, 50)); print(mp.nstr(f1, 50)); print(mp.nstr(kap[1], 50))
