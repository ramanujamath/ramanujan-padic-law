# (H_z) for Leg54 at z = 1/8748, series 17+160n, through Proposition prop:legmicro:
#   g(eps) = (1-p)(1-lam z)^h sum_{k<=h} (alpha+beta(k+eps)) w0^k Zhat_k(eps),  eps = -p/2,
#   Zhat_k(w) = P_k(w) sum_{j<=k} e_j(w),  P_k = 108^k (1/2+w)_k (1/3+w)_k (2/3+w)_k/(1+w)_k^3,
#   e_j(w) = -(1+w)_{j-1}^3 / (108 (1/2+w) (j-1)! (1/3+w)_j (2/3+w)_j),
#   Yhat == (2/p)(T_1 - g(eps))  (mod p),  T_1 = sum_{n<p} (A+Bn) s_n z^n,
#   s_n = sum_k (-1)^k lam^{n-k} binom(n-1/2, n-k) Y_k,  Y_k = g_k sum_{j<=k} c_j,  g_k = C(2k,k)(3k)!/k!^3,
#   c_j = -27^j j!^3/(54 j^2 (3j)!).
# Check: Yhat == Q_z + (193/5) chi_{-3}(p) L(3-p, chi_{-3})  (mod p),  Q_z = 6/5 Li2(-2) - 12/5 q2^2 - 6/5 q2 q3 - 6/5 q3^2.
import sys
from fractions import Fraction as Fr
from math import comb, factorial
from sympy import primerange, bernoulli, Rational, kronecker_symbol as kr
A, B, z, lam = 17, 160, Fr(1, 8748), 108
w0 = -z/(1-lam*z); alpha = A-Fr(lam, 2)*B*w0; beta = B*(1-lam*w0)
def poch(a, n):
    r = Fr(1)
    for t in range(n): r *= a+t
    return r
def g_eps(p):
    h = (p-1)//2; eps = Fr(-p, 2); S = Fr(0); E = Fr(0)
    for k in range(1, h+1):
        E += -poch(1+eps, k-1)**3/(108*(Fr(1, 2)+eps)*factorial(k-1)*poch(Fr(1, 3)+eps, k)*poch(Fr(2, 3)+eps, k))
        Pk = Fr(108)**k*poch(Fr(1, 2)+eps, k)*poch(Fr(1, 3)+eps, k)*poch(Fr(2, 3)+eps, k)/poch(1+eps, k)**3
        S += (alpha+beta*(k+eps))*w0**k*Pk*E
    return (1-p)*(1-lam*z)**h*S
def T1(p):
    Y = [Fr(0)]; acc = Fr(0)
    for k in range(1, p):
        acc += Fr(-27**k*factorial(k)**3, 54*k*k*factorial(3*k)); Y.append(comb(2*k, k)*factorial(3*k)//factorial(k)**3*acc)
    T = Fr(0)
    for n in range(1, p):
        s = sum((-1)**k*Fr(lam)**(n-k)*Fr(poch(Fr(n-k+1)-Fr(1, 2)+0, 0))*0 for k in range(0))  # placeholder
        s = Fr(0)
        for k in range(1, n+1):
            bn = poch(Fr(k)+Fr(1, 2), n-k)/factorial(n-k)       # binom(n-1/2, n-k) = (k+1/2)_{n-k}/(n-k)!
            s += (-1)**k*Fr(lam)**(n-k)*bn*Y[k]
        T += (A+B*n)*s*z**n
    return T
def red(x, m): return x.numerator*pow(x.denominator, -1, m) % m
def Li2(x, p): return sum(pow(x, k, p)*pow(k, -2, p) for k in range(1, p)) % p
def L3(p):
    n = p-2; Bv = sum(kr(-3, a)*bernoulli(n, Rational(a, 3)) for a in (1, 2))*Rational(3)**(n-1)
    v = -Bv/n; return int(v.p*pow(int(v.q), -1, p)) % p
if __name__ == '__main__':
    PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    bad = []; n = 0
    for p in primerange(13, PMAX):
        if p in (2, 3, 5): continue
        P2 = p*p; ge = g_eps(p); t1 = T1(p)
        if (ge.denominator % p == 0) or (t1.denominator % p == 0): bad.append(('nonintegral', p)); continue
        d = (red(t1, P2)-red(ge, P2)) % P2
        if d % p: bad.append(('T1 != g(eps) mod p', p)); continue
        Yh = 2*(d//p)*1 % p
        q2 = ((pow(2, p-1, P2)-1)//p) % p; q3 = ((pow(3, p-1, P2)-1)//p) % p; i5 = pow(5, -1, p)
        Qz = (6*i5*Li2(p-2, p)-12*i5*q2*q2-6*i5*q2*q3-6*i5*q3*q3) % p
        rhs = (Qz+193*i5*kr(-3, p)*L3(p)) % p
        n += 1
        if Yh != rhs: bad.append(('law', p))
    print(n, 'primes checked, failures:', bad)
