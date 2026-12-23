"""Y = B*T0 + sum_{k<p} (A+Bk) sigma_k'(0) z^k  (mod p) for the five rational-W L8 series,
computed with dual numbers mod p (sigma_k(w) in Z_(p)[[w]] for k<p).  Also T1 mod p and E_{p-3} mod p.
"""
import sys
from fractions import Fraction as Fr
from sympy import primerange

SERIES = {'1/64': (1, 6, Fr(1, 64)), '1/1600': (61, 462, Fr(1, 1600)), '-1/128': (7, 30, Fr(-1, 128)),
          '-1/768': (11, 70, Fr(-1, 768)), '-1/156800': (2081, 24882, Fr(-1, 156800))}

def md(f, p): return f.numerator * pow(f.denominator, -1, p) % p

def sigma_dual(p):
    """sigma_k(w) mod (p, w^2) for k<p as pairs (a,b)."""
    inv = lambda a: pow(a % p, -1, p)
    def dmul(x, y): return ((x[0]*y[0]) % p, (x[0]*y[1]+x[1]*y[0]) % p)
    def dinv(x): i = inv(x[0]); return (i, (-x[1]*i*i) % p)
    # sigma_1 = (1-4w^2)/(1+w)^3 = (1, -3) mod w^2
    sg = [(0, 0), (1, p-3)]
    for k in range(2, p):
        n = (k, 1)
        n3 = dmul(dmul(n, n), n)
        # P(n) = 2(2n-1)(12n^2-12n+4), Q(n) = 128(n-1)(2n-3)(2n-1) as dual numbers in n=k+w
        Pv = (2*(2*k-1)*(12*k*k-12*k+4) % p, (2*(2*(12*k*k-12*k+4)) + 2*(2*k-1)*(24*k-12)) % p)
        Qa = 128*(k-1)*(2*k-3)*(2*k-1)
        Qb = 128*((2*k-3)*(2*k-1) + (k-1)*2*(2*k-1) + (k-1)*(2*k-3)*2)
        Qv = (Qa % p, Qb % p)
        a = dmul(Pv, sg[-1]); b = dmul(Qv, sg[-2])
        sg.append(dmul(dinv(n3), ((a[0]-b[0]) % p, (a[1]-b[1]) % p)))
    return sg

def euler_mod(p):
    # E_{p-3} == chi_{-4}(p) * 4 * sum_{k<=p/4} 1/k^2 ... normalisation fixed against sympy below
    s = sum(pow(k*k, -1, p) for k in range(1, p//4+1)) % p
    return s

def YT(p, name, sg=None):
    A, B, z = SERIES[name]
    zz = md(z, p); sg = sg or sigma_dual(p)
    T1 = 0; Y = 0; zk = 1
    for k in range(p):
        T1 += (A+B*k)*sg[k][0]*zk; Y += (B*sg[k][0] + (A+B*k)*sg[k][1])*zk
        zk = zk*zz % p
    return T1 % p, Y % p

if __name__ == '__main__':
    from sympy import euler
    for p in primerange(11, 60):
        e = int(euler(p-3)) % p
        s = euler_mod(p); chi = 1 if p % 4 == 1 else -1
        print(p, e, s, [(c*s) % p for c in (1, -1, 4, -4, 2, -2, pow(4, -1, p), (-pow(4, -1, p)) % p)])
