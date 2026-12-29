# L8 at z = 1/64 (series 1+6n, y = 16z = 1/4): the deformed companion g(w) of Lemma d2exact in the binomial form of
# Proposition prop:L8Yhatmodp, evaluated at w = eps = -p/2, where it terminates:
#   g(eps) = 1/2 sum_{n<=h} phi_n(eps) 4^{-n} (-h)_n/(1+eps)_n y^n sum_{j<=h-n} (A+B(n+j+eps)) (n-h)_j/j! y^j,
#   (n+w)^2 phi_n = 16(n-1+w)^2 phi_{n-2} + (-4)^{n-1} (1+w)_{n-1}/(n-1)!.
# Since g has p-integral Taylor coefficients, g(eps) == T_1 - (p/2) Yhat (mod p^2).  With the T_1 law
# (4cz T_1 == X^lambda - (1/2) chi p E, X^lambda = -lambda_2 at 1/64) and the target Yhat == -q2^2/4 (cor:L8Yhat64):
#   (G64)  g(eps) == -qt2/2 + p (3/8 q2^2 - 1/4 chi_{-4}(p) E_{p-3})   (mod p^2),   qt2 = (2^{p-1}-1)/p.
import sys
from fractions import Fraction as Fr
from math import factorial
from sympy import primerange, euler
A, B, y = 1, 6, Fr(1, 4)
def poch(a, n):
    r = Fr(1)
    for t in range(n): r *= a+t
    return r
def g_eps(p):
    h = (p-1)//2; e = Fr(-p, 2)
    phi = {-1: Fr(0), 0: Fr(0)}
    for n in range(1, h+1):
        phi[n] = (16*(n-1+e)**2*phi[n-2]+Fr(-4)**(n-1)*poch(1+e, n-1)/factorial(n-1))/(n+e)**2
    S = Fr(0)
    for n in range(1, h+1):
        inner = sum((A+B*(n+j+e))*poch(Fr(n-h), j)/factorial(j)*y**j for j in range(h-n+1))
        S += phi[n]*Fr(1, 4**n)*poch(Fr(-h), n)/poch(1+e, n)*y**n*inner
    return S/2
def red(x, m): return x.numerator*pow(x.denominator, -1, m) % m
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    bad = []; n = 0
    for p in primerange(11, PMAX):
        P2 = p*p; v = g_eps(p)
        if v.denominator % p == 0: bad.append(('nonint', p)); continue
        qt2 = ((pow(2, p-1, p**3)-1)//p) % P2; q2 = qt2 % p
        chi = 1 if p % 4 == 1 else -1; E = int(euler(p-3)) % p
        rhs = (-qt2*pow(2, -1, P2)+p*(3*q2*q2*pow(8, -1, p)-chi*E*pow(4, -1, p))) % P2
        n += 1
        if red(v, P2) != rhs: bad.append(p)
    print(n, 'primes, (G64) failures:', bad)

# ---- Ramanujan form (prop:L8micro64R):  g(eps) = -2 (3/4)^h sum_m m C(h,m) 3^{-m} R((m-h)/2)/(2m-p)^3,
#      8c(2c+1)(4c+1) R(c+1) - 9(4c+3)^3 R(c) = -9(4c+3)^3 (8c-1),  R(0) = -1, R(-1/2) = -5.
def R_c(c, _cache={}):
    if c == 0: return Fr(-1)
    if c == Fr(-1, 2): return Fr(-5)
    if c not in _cache:
        _cache[c] = (8*c*(2*c+1)*(4*c+1)*R_c(c+1)+9*(4*c+3)**3*(8*c-1))/(9*(4*c+3)**3)
    return _cache[c]
def g_ramanujan(p):
    from math import comb
    h = (p-1)//2
    return -2*Fr(3, 4)**h*sum(Fr(1, 3**m)*m*comb(h, m)*R_c(Fr(m-h, 2))/Fr(2*m-p)**3 for m in range(1, h+1))
def check_ramanujan(primes=(11, 13, 17, 19, 23, 29, 31, 37)):
    return all(g_ramanujan(p) == g_eps(p) for p in primes)

# ---- one-index form (2026-12-29): with W_0=W_1=1, W_{t+2}/W_t = 9(2t+1)^3/(4(t+1)(t+2)(2t+3)),
#      rho_t = R(-t/2) = -(1/W_t) sum_{s<=t, s==t mod 2} (4s+1) W_s,
#      g(eps) = (p-1) 4^{-h} sum_{t<h} C(h-1,t) 3^t rho_t/(2t+1)^3   (exact).
def rho_t(t):
    W = {0: Fr(1), 1: Fr(1)}
    for s in range(2, t+1): W[s] = W[s-2]*Fr(9*(2*s-3)**3, 4*(s-1)*s*(2*s-1))
    return -sum((4*s+1)*W[s] for s in range(t % 2, t+1, 2))/W[t]
def g_oneindex(p):
    from math import comb
    h = (p-1)//2
    return (p-1)*Fr(1, 4**h)*sum(comb(h-1, t)*3**t*rho_t(t)/Fr((2*t+1)**3) for t in range(h))
def check_oneindex(primes=(11, 13, 17, 19, 23, 29, 31, 37, 41, 43)):
    return all(g_oneindex(p) == g_eps(p) and rho_t(t) == R_c(Fr(-t, 2)) for p in primes for t in range(12))
