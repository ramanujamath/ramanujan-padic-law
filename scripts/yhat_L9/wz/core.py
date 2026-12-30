"""Core sums for (D_z): weights, companion, classes, all mod p^K (pure Python)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'd2_four'))
from common import primes, md, fq, Lm3, Li2
from fractions import Fraction as Fr
from math import comb

L9 = (9, 3, 27)
F1039 = (10, 3, 9)

def weights(p, K=3):
    """w_M = p/((2M+1)binom(2M,M)) mod p^K for 0<=M<p."""
    Mod = p**K
    w = []
    for m in range(p):
        cb = (2*m+1)*comb(2*m, m)
        e = 0
        while cb % p == 0: cb //= p; e += 1
        assert e <= 1
        w.append(pow(p, 1-e, Mod)*pow(cb, -1, Mod) % Mod)
    return w

def zag(abc, N, Mod):
    a, b, c = abc
    u = [1, b % Mod]; t = [0, pow(2, -1, Mod)]
    for n in range(2, N):
        d = pow(n*n, -1, Mod)
        for y in (u, t):
            y.append(((a*n*n - a*n + b)*y[n-1] - c*(n-1)**2*y[n-2])*d % Mod)
    return u, t

def kappa(N, Mod):
    """L9: j^2 k_j + 27(j-1)(j-2)k_{j-3} = (-3)^{j-1}, k_0=0."""
    k = [0]*N
    for j in range(1, N):
        prev = k[j-3] if j >= 3 else 0
        k[j] = ((-3)**(j-1) - 27*(j-1)*(j-2)*prev) * pow(j*j, -1, Mod) % Mod
    return k

def Dsum(y, z, A, B, c, p, w, Mod):
    x = md(Fr(1)/(c*z), Mod)
    tot = 0; xm = 1
    for m in range(p):
        tot += (B*m + B - A)*xm*w[m]*y[m]
        xm = xm*x % Mod
    return tot % Mod

def qt(l, p, Mod):
    """exact Fermat quotient (l^{p-1}-1)/p mod Mod (Mod | p^2)."""
    return ((pow(l, p-1, p**4) - 1)//p) % Mod
