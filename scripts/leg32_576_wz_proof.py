"""Leg32 at z = 1/576 (good side w0 = -1/512): proof of the good-side evaluation (thm:leg576 in sec/digits.tex).

Sigma_p = sum_{k<=n} a_k E_k,  a_k = (6k+1) C(2k,k)^3 / (-512)^k,  E_k = sum_{j<=k} 16^j/(j^2 C(2j,j)^2),  n = (p-1)/2.
Claim: Sigma_p == 6 (2/p) q_p(3) (mod p).
Checks (exact, Fractions):
 (1) the WZ pair H(n,k) = (-1/8)^n (-2)^k (1/2)_{n+k} (1/2)_{n-k}^2 / (n!^2 (n-k)!)  (0 <= k <= n, else 0),
     F = (6n-2k+1) H, G = 16 n^2/(2n+2k-1) H:  F(n,k-1) - F(n,k) = G(n+1,k) - G(n,k) for 0<=n<=N, 1<=k<=n+2;
     F(n,0) = a_n; P_{m-1} = sum_{k=1}^m G(m,k) for m <= N;
 (2) e_j G(j,k) = 8 (-1/8)^j (-2)^k (1/2)_{j+k-1} (1/2)_{j-k}^2 / ((1/2)_j^2 (j-k)!);
 (3) the reduced double sum R(n) = 8^{1-n} sum_i C(n,i) 8^i f(i), f(i) = sum_k 4^{-k} (i-k)!^2/(i! (i-2k+1)!),
     equals 8^{1-n} (3^{2n+1}-3)/(4(2n+1)) exactly (n <= N), and Sigma_p == R((p-1)/2) (mod p) (5 <= p < PMAX);
 (4) the generating function: sum_i f(i) z^i = int_0^1 z dt/(4(1-z+zt) - z^2 t(1-t)) (coefficients, sympy) and
     F(8v/(1-v))/(1-v) = (1/4) sum_m (3^{2m+1}-3) v^m/(2m+1) (series to order 12);
 (5) Sigma_p == 6 (2/p) q_p(3) (mod p) from the definition, 5 <= p < PMAX.
Usage: python3 scripts/leg32_576_wz_proof.py [PMAX] [N]"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300
N = int(sys.argv[2]) if len(sys.argv) > 2 else 30
h = Fr(1, 2)
def poch(a, m):
    r = Fr(1)
    for i in range(m): r *= a + i
    return r
def H(n, k):
    if k < 0 or k > n: return Fr(0)
    return Fr(-1, 8)**n * Fr(-2)**k * poch(h, n+k) * poch(h, n-k)**2 / (factorial(n)**2 * factorial(n-k))
def F(n, k): return (6*n-2*k+1)*H(n, k)
def G(n, k): return Fr(16*n*n, 2*n+2*k-1)*H(n, k)
def a(k): return Fr((6*k+1)*comb(2*k, k)**3, (-512)**k)
def e(j): return Fr(16**j, j*j*comb(2*j, j)**2)
ok1 = all(F(n, k-1)-F(n, k) == G(n+1, k)-G(n, k) for n in range(N+1) for k in range(1, n+3))
ok1 &= all(F(n, 0) == a(n) for n in range(N+1))
P = [Fr(0)]; s = Fr(0)
for m in range(N+1): s += a(m); P.append(s)          # P[m+1] = P_m
ok1 &= all(P[m] == sum(G(m, k) for k in range(1, m+1)) for m in range(1, N+1))
print('(1) WZ identity, F(n,0)=a_n, P_{m-1} = sum_k G(m,k):', ok1)
ok2 = all(e(j)*G(j, k) == 8*Fr(-1, 8)**j*Fr(-2)**k*poch(h, j+k-1)*poch(h, j-k)**2/(poch(h, j)**2*factorial(j-k))
          for j in range(1, N+1) for k in range(1, j+1))
print('(2) e_j G(j,k) formula:', ok2)
def f(i): return sum(Fr(factorial(i-k)**2, 4**k*factorial(i)*factorial(i-2*k+1)) for k in range(1, (i+1)//2+1))
def R(n): return Fr(8)**(1-n)*sum(comb(n, i)*8**i*f(i) for i in range(n+1))
ok3 = all(R(n) == Fr(8)**(1-n)*Fr(3**(2*n+1)-3, 4*(2*n+1)) for n in range(1, N+1))
print('(3a) R(n) = 8^(1-n)(3^(2n+1)-3)/(4(2n+1)):', ok3)
def md(x, p): return x.numerator*pow(x.denominator, -1, p) % p
bad = []
for p in sp.primerange(5, PMAX):
    n = (p-1)//2
    E = Fr(0); S = Fr(0)
    for k in range(n+1):
        if k: E += e(k)
        S += a(k)*E
    # reduced double sum over j,k (proof, step 2)
    Rd = Fr(0)
    for k in range(1, n+2):
        for j in range(k, n+2-k):
            Rd += Fr(2**k*factorial(n)*factorial(n-j)**2, 8**j*factorial(n-j-k+1)*factorial(j-k)*factorial(n-j+k)**2)
    Rd *= 8
    q3 = Fr(pow(3, p-1)-1, p)
    tgt = 6*sp.legendre_symbol(2, p)*q3
    if not (md(S, p) == md(Rd, p) == md(R(n), p) == md(tgt, p)): bad.append(p)
print('(3b),(5) Sigma_p == reduced sum == R(n) == 6(2/p)q_p(3) mod p, 5<=p<%d; failures:' % PMAX, bad)
z, t, v = sp.symbols('z t v')
den = 4*(1-z+z*t)-z**2*t*(1-t)
ser = sp.series(z/den, z, 0, 14).removeO()
coef = [sp.integrate(sp.expand(ser.coeff(z, i)), (t, 0, 1)) for i in range(14)]
ok4 = all(coef[i] == sp.Rational(f(i).numerator, f(i).denominator) for i in range(1, 14)) and coef[0] == 0
Fz = sum(c*z**i for i, c in enumerate(coef))
Psi = sp.series(Fz.subs(z, 8*v/(1-v))/(1-v), v, 0, 12).removeO()
ok4 &= all(sp.simplify(Psi.coeff(v, m)-sp.Rational(3**(2*m+1)-3, 4*(2*m+1))) == 0 for m in range(12))
print('(4) generating function and Psi series:', ok4)
