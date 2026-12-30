# Shared data for the piece E of (H_z) at 1/8748 (Leg54, 17+160n).
#   G0 = sum_{1<=j<=k<=h} a_k f_j,  a_k = (18+162k)(-1/80)^k t_k,  t_k = (1/2)_k(1/3)_k(2/3)_k/k!^3,
#   f_j = (j-1)!^2/((1/3)_j(2/3)_j) = 27^j/(j^2 C(3j,j) C(2j,j)),
#   g(0) = -(1-p)(80/81)^h G0/54,   E = (g(0)-T_1)/p  (mod p).
import sys, os
from functools import lru_cache
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange, bernoulli, Rational, kronecker_symbol as kr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from padic import P
K = 7
def q(a, p):
    a = Fr(a); n, d = a.numerator, a.denominator; P2 = p*p
    f = lambda x: ((pow(x, p-1, P2)-1)//p) % p
    return (f(abs(n))-f(d)) % p if n > 0 else (f(-n)-f(d)) % p
def Li2(x, p):
    x = Fr(x); x = x.numerator*pow(x.denominator, -1, p) % p
    return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
@lru_cache(None)
def L3(p):
    n = p-2; Bv = sum(kr(-3, a)*bernoulli(n, Rational(a, 3)) for a in (1, 2))*Rational(3)**(n-1)
    v = -Bv/n; return int(v.p*pow(int(v.q), -1, p)) % p
def chiL(p): return kr(-3, p)*L3(p) % p
def terms(p):
    """lists a[k], f[j] (k,j=0..h) as p-adic numbers"""
    h = (p-1)//2; one = P.of(p, K, 1)
    a = [None]*(h+1); f = [None]*(h+1); t = one; ff = one
    for k in range(0, h+1):
        if k > 0:
            t = t*(Fr(1, 2)+k-1)*(Fr(1, 3)+k-1)*(Fr(2, 3)+k-1)/(k**3)
            ff = ff*(Fr(k-1)**2 if k > 1 else 1)/((Fr(1, 3)+k-1)*(Fr(2, 3)+k-1))
            f[k] = ff
        a[k] = t*(18+162*k)*P.of(p, K, Fr(-1, 80))**k
    return a, f
def G0(p):
    h = (p-1)//2; a, f = terms(p); S = P.of(p, K, 0); F = P.of(p, K, 0)
    for k in range(1, h+1):
        F = F+f[k]; S = S+a[k]*F
    return S
def g0(p):
    h = (p-1)//2
    return -(1-p)*P.of(p, K, Fr(80, 81))**h*G0(p)/54
def T1_direct(p):
    A, B, z, lam = 17, 160, Fr(1, 8748), 108
    one = P.of(p, K, 1); Y = [P.of(p, K, 0)]; acc = P.of(p, K, 0); gk = one
    cj = one  # c_j = -27^j j!^3/(54 j^2 (3j)!)
    for k in range(1, p):
        gk = gk*Fr((2*k)*(2*k-1), k*k)*Fr((3*k)*(3*k-1)*(3*k-2), k**3)*Fr(k*k, 1)/(k*k)  # C(2k,k)(3k)!/k!^3
        acc = acc + P.of(p, K, Fr(-1, 54))*P.of(p, K, 27)**k*fact3(p, k)/(k*k)
        Y.append(gk*acc)
    T = P.of(p, K, 0); zP = P.of(p, K, z)
    for n in range(1, p):
        s = P.of(p, K, 0); bn = one  # binom(n-1/2, n-k) for k=n down
        for k in range(n, 0, -1):
            # bn = binom(n-1/2, n-k) = (k+1/2)_{n-k}/(n-k)!
            s = s + ((-1)**k)*P.of(p, K, lam)**(n-k)*bn*Y[k]
            m = n-k+1  # next: binom(n-1/2, m) = binom(n-1/2,m-1)*(n-1/2-m+1)/m
            bn = bn*(Fr(2*n-1, 2)-m+1)/m
        T = T + (A+B*n)*s*zP**n
    return T
_f3 = {}
def fact3(p, k):
    """k!^3/(3k)! as p-adic"""
    key = (p, k)
    if key in _f3: return _f3[key]
    r = P.of(p, K, 1)
    for i in range(1, k+1): r = r*Fr(i**3, (3*i)*(3*i-1)*(3*i-2))
    _f3[key] = r; return r
def _unused(p):
    """proved T_1 law mod p^2 (Thm legT1all): X^lam/(4cz) + p chi (c_z/(2b)+A/4) L, c=729,b=21,c_z=-147/5"""
    # from leg8748: T1 == -(6/5)(lam2 + 2 lam3)*(1/(4cz)*...)  -- computed numerically instead
    raise NotImplementedError
def E_val(p, t1=None):
    P2 = p*p; G = g0(p); t = T1_direct(p) if t1 is None else t1
    d = (G-t); assert d.mod(1) == 0 if d.v >= 0 else False
    return (d.mod(2)//p) % p
def E_law(p):
    q2, q3, q5 = q(2, p), q(3, p), q(5, p); cL = chiL(p)
    five = 25*q5*q5-120*q2*q5-240*q3*q5+30*Li2(Fr(1, 5), p)+20*Li2(Fr(-1, 5), p)
    rhs = (216*q2+432*q3-388*q2*q2+864*q3*q3-492*q2*q3-20*Li2(-2, p)+171*cL+five) % p
    return rhs*pow(180, -1, p) % p

def Lval(p, D, n=None):
    """L(3-p, chi_D) mod p via B_{n,chi} == (1/(fp)) sum_{a<=fp} chi(a) a^n (mod p), n=p-2."""
    n = p-2 if n is None else n; f = abs(D); P2 = p*p
    s = sum(kr(D, a)*pow(a, n, P2) for a in range(1, f*p+1)) % P2
    assert s % p == 0
    B = (s//p)*pow(f, -1, p) % p
    return (-B*pow(n, -1, p)) % p
def Bp3(p):
    # B_{p-3} mod p via sum_{a<=p} a^{p-3} == p B_{p-3} (mod p^2)
    P2 = p*p; s = sum(pow(a, p-3, P2) for a in range(1, p+1)) % P2
    return (s//p) % p
BASIS_NAMES = ['1', 'q2', 'q3', 'q5', 'q2^2', 'q3^2', 'q5^2', 'q2q3', 'q2q5', 'q3q5', 'Li(-2)', 'Li(1/5)', 'Li(-1/5)', 'chiL3', 'chiL15', 'chiL4', 'Bp3']
def basis(p, which=None):
    q2, q3, q5 = q(2, p), q(3, p), q(5, p)
    vals = {'1': 1, 'q2': q2, 'q3': q3, 'q5': q5, 'q2^2': q2*q2, 'q3^2': q3*q3, 'q5^2': q5*q5, 'q2q3': q2*q3,
            'q2q5': q2*q5, 'q3q5': q3*q5, 'Li(-2)': Li2(-2, p), 'Li(1/5)': Li2(Fr(1, 5), p), 'Li(-1/5)': Li2(Fr(-1, 5), p),
            'chiL3': kr(-3, p)*Lval(p, -3), 'chiL15': kr(-15, p)*Lval(p, -15), 'chiL4': kr(-4, p)*Lval(p, -4), 'Bp3': Bp3(p)}
    names = which or BASIS_NAMES
    return [vals[n] % p for n in names]
